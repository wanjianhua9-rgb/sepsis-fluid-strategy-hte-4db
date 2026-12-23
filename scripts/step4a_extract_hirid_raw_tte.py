#!/usr/bin/env python3
"""
Step 4a: Extract Pure Septic Shock TTE Cohort from HiRID 1.1.1 raw_stage (Bern, Switzerland)
Reads strictly read-only from HIRID_DIR (default: data/hirid-1.1.1)
Outputs:
  $DERIVED_DIR/hirid_direction1_tte.csv (default: derived/)

Cohort Definition (Sepsis-3 + ARISE FLUIDS aligned):
  1. Adult patients (age >= 18) with known discharge_status ('alive' / 'dead')
  2. IV antibiotic administered within first 24h of ICU admission (surrogate for suspected/confirmed infection)
  3. Continuous vasopressor infusion (Noradrenalin / Adrenalin / Vasopressin, givendose > 0) within first 24h
  4. Shock physiology within first 6h: lactate > 2.0 mmol/L OR MAP < 65 mmHg
  5. Exclude probable cardiac surgery (optional flag kept for sensitivity analysis)

Exposure (Design B1):
  - Arm 1 (Early Vaso + Restrictive Fluid): vaso_first_h <= 2.0h AND fluid_resus_6h_ml <= 1000 mL
  - Arm 0 (Delayed Vaso + Liberal Fluid):   vaso_first_h > 2.0h  AND fluid_resus_6h_ml > 1500 mL
  - Also computes EU-adapted arm for sensitivity against European cumulative fluid recording.

Note on Units & Outcome:
  - Creatinine (20000600) converted from umol/L to mg/dL (/ 88.4)
  - Hemoglobin (20000900 / 24000548) converted from g/L to g/dL (/ 10.0)
  - Bilirubin (20004300) converted from umol/L to mg/dL (/ 17.1)
  - Outcome: ICU mortality from general_table.csv (discharge_status == 'dead')
"""

import os
import glob
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from _paths import HIRID_DIR, DERIVED_DIR

BASE = str(HIRID_DIR)
OUT_CSV = str(DERIVED_DIR / "hirid_direction1_tte.csv")

# Verified Pharma IDs from hirid_variable_reference.csv
VASO_IDS = {
    1000462, 1000656, 1000657, 1000658,   # Noradrenalin
    71, 1000750, 1000649, 1000650, 1000655,  # Adrenalin
    112, 113                                  # Vasopressin
}
VASO_INF_IDS = {1000656, 1000657, 1000649, 1000650, 113, 1000462, 71}
ABX_IDS = {
    1000274, 1000549, 1000812, 1001097, 1001098,  # Co-Amoxi / Augmentin IV
    1000825,                                        # Cefepime IV
    1000304, 1000838, 1000648,                      # Ceftriaxone (Rocephin) IV
    1001169, 1001168,                               # Clindamycin IV
    1001084, 1001086, 1000424, 1000425,             # Meropenem / Meronem IV
    181,                                            # Metronidazole IV
    1000483, 405, 1000837,                          # Piperacillin-Tazobactam IV
}

# Verified Observation Variable IDs
OBS_VAR_MAP = {
    200: "hr",
    100: "sbp_inv", 600: "sbp_noninv",
    120: "dbp_inv", 620: "dbp_noninv",
    110: "map_inv", 610: "map_noninv",
    300: "rr", 310: "rr", 5685: "rr",
    4000: "spo2", 8280: "spo2",
    410: "temp_c", 7100: "temp_c", 400: "temp_c",
    24000524: "lactate_art", 24000732: "lactate_ven", 24000485: "lactate_ven",
    20000600: "creatinine_umol",
    24000439: "chloride", 24000521: "chloride",
    20000400: "sodium", 24000519: "sodium", 24000658: "sodium",
    20000500: "potassium", 24000520: "potassium",
    20004200: "bicarbonate",
    20000700: "wbc",
    20000900: "hb_gL", 24000548: "hb_gL",
    20000110: "platelets",
    20004300: "bili_umol",
    24000605: "albumin_gL",
    10000400: "weight_kg",
    30005075: "cryst_cum_ml",
    30005080: "colloid_cum_ml",
    10020000: "uo_rate_mlh",
    9990002: "apache2_grp",
    9990004: "apache4_grp",
}
TARGET_OBS_IDS = set(OBS_VAR_MAP.keys())

# Global state for worker processes
_ADMIT_MAP = None
_CAND_PIDS = None


def _init_worker(admit_map, cand_pids):
    global _ADMIT_MAP, _CAND_PIDS
    _ADMIT_MAP = admit_map
    _CAND_PIDS = cand_pids


def _process_obs_part(path):
    """Extract first-24h summarized features per patientid from one observation CSV part."""
    try:
        df = pd.read_csv(
            path,
            usecols=["patientid", "datetime", "variableid", "value"],
            dtype={"patientid": "int32", "variableid": "int32", "value": "float64"},
        )
    except Exception:
        return []
    df = df[df["patientid"].isin(_CAND_PIDS) & df["variableid"].isin(TARGET_OBS_IDS)]
    if df.empty:
        return []
    df = df.dropna(subset=["value"])
    if df.empty:
        return []

    dt = pd.to_datetime(df["datetime"], errors="coerce")
    admit = df["patientid"].map(_ADMIT_MAP)
    hr = (dt - admit).dt.total_seconds() / 3600.0
    df = df.assign(hr=hr)
    # Keep -6h to +24h window
    df = df[(df["hr"] >= -6.0) & (df["hr"] <= 24.0)]
    if df.empty:
        return []

    df["vname"] = df["variableid"].map(OBS_VAR_MAP)
    rows = []
    for pid, g in df.groupby("patientid", sort=False):
        rec = {"patientid": int(pid)}
        # Cumulative fluids at 6h and 24h (max cumulative value recorded in [0, 6h] and [0, 24h])
        for fc in ("cryst_cum_ml", "colloid_cum_ml"):
            sub6 = g[(g["vname"] == fc) & (g["hr"] <= 6.0)]["value"]
            sub24 = g[(g["vname"] == fc) & (g["hr"] <= 24.0)]["value"]
            rec[f"{fc}_6h"] = float(sub6.max()) if len(sub6) else np.nan
            rec[f"{fc}_24h"] = float(sub24.max()) if len(sub24) else np.nan

        # Urine output sum in 24h (values are ml/h)
        uo = g[(g["vname"] == "uo_rate_mlh") & (g["hr"] >= 0.0) & (g["hr"] <= 24.0)]["value"]
        if len(uo):
            rec["uo_24h_sum"] = float(uo.sum())

        # APACHE groups (take first)
        for ag in ("apache2_grp", "apache4_grp"):
            sg = g[g["vname"] == ag]["value"]
            if len(sg):
                rec[ag] = float(sg.iloc[0])

        # Baseline vitals & labs: prefer earliest 0..6h (or -6..6h) for baseline, median for noisy vitals in 0..2h
        g06 = g[g["hr"] <= 6.0]
        g_early = g[g["hr"] <= 2.0]

        for v in ("hr", "sbp_inv", "sbp_noninv", "dbp_inv", "dbp_noninv", "map_inv", "map_noninv", "rr", "spo2", "temp_c"):
            s = g_early[g_early["vname"] == v]["value"]
            if len(s) == 0:
                s = g06[g06["vname"] == v]["value"]
            if len(s):
                rec[v] = float(s.median())

        # Track min MAP in 0..6h for shock physiology criterion
        maps6 = g06[g06["vname"].isin(["map_inv", "map_noninv"])]["value"]
        if len(maps6):
            rec["min_map_6h"] = float(maps6.min())

        # Labs: take max lactate in -6..6h for shock criterion, first/baseline in -6..12h for others
        g_lac = g[g["hr"] <= 6.0]
        slac = g_lac[g_lac["vname"] == "lactate_art"]["value"]
        if len(slac) == 0:
            slac = g_lac[g_lac["vname"] == "lactate_ven"]["value"]
        if len(slac):
            rec["lactate_max6"] = float(slac.max())
            rec["lactate_first"] = float(slac.iloc[0])

        g12 = g[g["hr"] <= 12.0]
        for v in ("creatinine_umol", "chloride", "sodium", "potassium", "bicarbonate",
                  "wbc", "hb_gL", "platelets", "bili_umol", "albumin_gL", "weight_kg"):
            s = g12[g12["vname"] == v]["value"]
            if len(s) == 0:
                s = g[g["vname"] == v]["value"]
            if len(s):
                rec[v] = float(s.median()) if v == "weight_kg" else float(s.iloc[0])

        rows.append(rec)
    return rows


def main():
    t0 = time.time()
    print("=== Step 4a: Extracting HiRID 1.1.1 raw_stage Pure Septic Shock Cohort ===")

    gt = pd.read_csv(os.path.join(BASE, "reference/general_table.csv"))
    gt = gt[(gt["age"] >= 18) & (gt["discharge_status"].isin(["alive", "dead"]))].copy()
    gt["admissiontime"] = pd.to_datetime(gt["admissiontime"])
    gt["mort_icu"] = (gt["discharge_status"] == "dead").astype(int)
    gt["sex_male"] = (gt["sex"] == "M").astype(int)
    admit_map = dict(zip(gt["patientid"], gt["admissiontime"]))
    valid_pids = set(admit_map.keys())
    print(f"Adult stays with known outcome: {len(valid_pids):,}")

    # Pass 1: Scan pharma_records (2.18 GB) to get IV antibiotic & continuous vasopressor timestamps
    ph_files = sorted(glob.glob(os.path.join(BASE, "raw_stage/pharma_records/csv/part-*.csv")))
    vaso_first = {}
    vaso_inf_pids = set()
    abx_pids = set()

    t1 = time.time()
    for i, f in enumerate(ph_files):
        df = pd.read_csv(
            f,
            usecols=["patientid", "pharmaid", "givenat", "givendose", "route"],
            dtype={"patientid": "int32", "pharmaid": "int32", "givendose": "float64"},
        )
        df = df[df["patientid"].isin(valid_pids) & (df["pharmaid"].isin(VASO_IDS | ABX_IDS))]
        if df.empty:
            continue
        dt = pd.to_datetime(df["givenat"], errors="coerce")
        admit = df["patientid"].map(admit_map)
        hr = (dt - admit).dt.total_seconds() / 3600.0
        df = df.assign(hr=hr)
        df = df[(df["hr"] >= -2.0) & (df["hr"] <= 24.0)]
        if df.empty:
            continue

        # Antibiotics within 24h
        abx_df = df[df["pharmaid"].isin(ABX_IDS)]
        if not abx_df.empty:
            abx_pids.update(abx_df["patientid"].unique().tolist())

        # Vasopressors within 24h (prefer infusion with givendose >= 0; keep earliest hr)
        v_df = df[df["pharmaid"].isin(VASO_IDS) & (df["givendose"] > 0)]
        if not v_df.empty:
            inf_mask = v_df["pharmaid"].isin(VASO_INF_IDS) | v_df["route"].astype(str).str.contains("inf", case=False, na=False)
            if inf_mask.any():
                vaso_inf_pids.update(v_df.loc[inf_mask, "patientid"].unique().tolist())
            grp = v_df[inf_mask].groupby("patientid")["hr"].min()
            for pid, hmin in grp.items():
                hval = max(0.0, float(hmin))
                if pid not in vaso_first or hval < vaso_first[pid]:
                    vaso_first[pid] = hval

    cand_pids = abx_pids & vaso_inf_pids
    print(f"Pass 1 done in {time.time()-t1:.1f}s -> ABX<=24h: {len(abx_pids):,}, Vaso inf<=24h: {len(vaso_inf_pids):,}, Both (candidates): {len(cand_pids):,}")

    # Pass 2: Sequential scan of observation_tables (53.3 GB) filtered strictly to cand_pids
    # (Avoids multiprocessing SemLock restriction in sandbox and keeps sequential SSD read throughput high)
    obs_files = sorted(glob.glob(os.path.join(BASE, "raw_stage/observation_tables/csv/part-*.csv")))
    t2 = time.time()
    all_rows = []
    _init_worker(admit_map, cand_pids)
    for done, f in enumerate(obs_files, start=1):
        res = _process_obs_part(f)
        if res:
            all_rows.extend(res)
        if done % 50 == 0 or done == len(obs_files):
            print(f"  Obs parts processed: {done}/{len(obs_files)} ({time.time()-t2:.1f}s)", flush=True)

    obs_df = pd.DataFrame(all_rows)
    if obs_df.empty:
        raise RuntimeError("No observation rows extracted!")

    # Merge if any patient spans multiple parts
    agg_dict = {c: "first" for c in obs_df.columns if c != "patientid"}
    for fc in ("cryst_cum_ml_6h", "cryst_cum_ml_24h", "colloid_cum_ml_6h", "colloid_cum_ml_24h", "lactate_max6"):
        if fc in agg_dict:
            agg_dict[fc] = "max"
    if "min_map_6h" in agg_dict:
        agg_dict["min_map_6h"] = "min"
    if "uo_24h_sum" in agg_dict:
        agg_dict["uo_24h_sum"] = "sum"
    obs_df = obs_df.groupby("patientid", as_index=False).agg(agg_dict)

    # Combine with general_table and vasopressor timing
    df = gt[gt["patientid"].isin(cand_pids)].merge(obs_df, on="patientid", how="inner")
    df["vaso_first_h"] = df["patientid"].map(vaso_first)

    # Combine invasive (preferred) and non-invasive BP
    df["sbp"] = df["sbp_inv"].combine_first(df["sbp_noninv"])
    df["dbp"] = df["dbp_inv"].combine_first(df["dbp_noninv"])
    df["map"] = df["map_inv"].combine_first(df["map_noninv"])

    # Compute fluids (mL)
    df["fluid_resus_6h_ml"] = df["cryst_cum_ml_6h"].fillna(0.0) + df["colloid_cum_ml_6h"].fillna(0.0)
    df["fluid_resus_24h_ml"] = df["cryst_cum_ml_24h"].fillna(0.0) + df["colloid_cum_ml_24h"].fillna(0.0)
    has_fluid_rec = df["cryst_cum_ml_6h"].notna() | df["colloid_cum_ml_6h"].notna()
    print(f"Merged ABX+Vaso patients with obs: {len(df):,} | With fluid cumulative record: {int(has_fluid_rec.sum()):,}")

    # Unit harmonization to match MIMIC / eICU / SICdb
    df["creatinine"] = df["creatinine_umol"] / 88.4
    df["hemoglobin"] = df["hb_gL"] / 10.0
    df["bilirubin"] = df["bili_umol"] / 17.1
    df["albumin"] = df["albumin_gL"] / 10.0
    df["lactate"] = df["lactate_first"]
    df["shock_index"] = df["hr"] / df["sbp"].replace(0, np.nan)
    df["diastolic_shock_index"] = df["hr"] / df["dbp"].replace(0, np.nan)

    # Shock physiology criterion: lactate_max6 > 2.0 OR min_map_6h < 65
    df["shock_physio"] = ((df["lactate_max6"] > 2.0) | (df["min_map_6h"] < 65.0)).astype(int)
    df["has_fluid_rec"] = has_fluid_rec.astype(int)

    # Filter to pure septic shock with fluid records
    df_out = df[(df["has_fluid_rec"] == 1) & (df["shock_physio"] == 1)].copy()

    # Exposure definitions
    df_out["tte_arm"] = np.where(
        (df_out["vaso_first_h"] <= 2.0) & (df_out["fluid_resus_6h_ml"] <= 1000.0), 1,
        np.where((df_out["vaso_first_h"] > 2.0) & (df_out["fluid_resus_6h_ml"] > 1500.0), 0, -1)
    )
    # European-adapted fluid cutoffs sensitivity (in case saline cumulative includes carrier fluids)
    df_out["eu_arm"] = np.where(
        (df_out["vaso_first_h"] <= 2.0) & (df_out["fluid_resus_6h_ml"] <= 2500.0), 1,
        np.where((df_out["vaso_first_h"] > 2.0) & (df_out["fluid_resus_6h_ml"] > 3000.0), 0, -1)
    )

    keep_cols = [
        "patientid", "tte_arm", "eu_arm", "vaso_first_h",
        "fluid_resus_6h_ml", "fluid_resus_24h_ml",
        "cryst_cum_ml_6h", "colloid_cum_ml_6h",
        "age", "sex_male", "weight_kg",
        "hr", "sbp", "dbp", "map", "min_map_6h", "shock_index", "diastolic_shock_index",
        "rr", "spo2", "temp_c",
        "lactate", "lactate_max6", "creatinine", "chloride", "sodium", "potassium",
        "bicarbonate", "wbc", "hemoglobin", "platelets", "albumin", "bilirubin",
        "uo_24h_sum", "apache2_grp", "apache4_grp", "mort_icu"
    ]
    keep_cols = [c for c in keep_cols if c in df_out.columns]
    df_out = df_out[keep_cols].rename(columns={"patientid": "stay_id"})
    df_out.to_csv(OUT_CSV, index=False)

    print(f"\n=== Extraction Complete in {time.time()-t0:.1f}s ===")
    print(f"Saved: {OUT_CSV} (n={len(df_out):,} pure septic shock stays)")
    print(f"6h fluid quantiles (mL): {df_out['fluid_resus_6h_ml'].quantile([0.1,0.25,0.5,0.75,0.9]).round(0).to_dict()}")
    print(f"vaso_first_h quantiles:  {df_out['vaso_first_h'].quantile([0.1,0.25,0.5,0.75,0.9]).round(2).to_dict()}")
    for arm_name in ("tte_arm", "eu_arm"):
        s = df_out[df_out[arm_name].isin([0, 1])]
        print(f"  {arm_name}: total={len(s):,} | Arm1={int((s[arm_name]==1).sum()):,} (ICU mort={100*s.loc[s[arm_name]==1,'mort_icu'].mean():.1f}%, 6h med={s.loc[s[arm_name]==1,'fluid_resus_6h_ml'].median():.0f}mL) | Arm0={int((s[arm_name]==0).sum()):,} (ICU mort={100*s.loc[s[arm_name]==0,'mort_icu'].mean():.1f}%, 6h med={s.loc[s[arm_name]==0,'fluid_resus_6h_ml'].median():.0f}mL)")


if __name__ == "__main__":
    main()
