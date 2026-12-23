#!/usr/bin/env python3
"""
Step 1: MIMIC-IV 3.1 Formal Target Trial Emulation (TTE) Cohort Extraction
Vectorized Pandas C-engine implementation (fast, bounded memory, real-time progress).

Outputs:
  1. mimic_direction1_tte.csv      - Full analytic wide table
  2. mimic_table1_baseline.csv     - Baseline Table 1 (Arm 1 vs Arm 0 with SMD & missingness)
"""

import os
import gzip
import csv
import time
import math
from collections import defaultdict
from datetime import datetime
import numpy as np
import pandas as pd
from _paths import MIMIC_IV_DIR, DERIVED_DIR, RESULTS_DIR

HOSP = os.path.join(str(MIMIC_IV_DIR), "hosp")
ICU = os.path.join(str(MIMIC_IV_DIR), "icu")


def parse_dt(s):
    if not s:
        return None
    try:
        return datetime.strptime(s, "%Y-%m-%d %H:%M:%S")
    except ValueError:
        try:
            return datetime.strptime(s, "%Y-%m-%d")
        except ValueError:
            return None


def main():
    t_start = time.time()
    print("=== Step 1 (Pandas C-Engine): Extracting MIMIC-IV 3.1 TTE Cohort ===", flush=True)

    # 1. Patients & Admissions & Diagnoses
    patients = {}
    with gzip.open(os.path.join(HOSP, "patients.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            patients[int(r["subject_id"])] = {
                "age": int(r["anchor_age"]),
                "sex_male": 1 if r["gender"] == "M" else 0,
                "dod": parse_dt(r["dod"]),
            }

    adms = {}
    with gzip.open(os.path.join(HOSP, "admissions.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            adms[int(r["hadm_id"])] = {
                "deathtime": parse_dt(r["deathtime"]),
                "hosp_mort": 1 if r["hospital_expire_flag"] == "1" else 0,
            }

    sepsis_hadms, septic_shock_hadms = set(), set()
    comorb = defaultdict(lambda: {
        "chf": 0, "ckd": 0, "cirrhosis": 0, "copd": 0, "diabetes": 0,
        "hypertension": 0, "malignancy": 0,
        "inf_pulm": 0, "inf_abd": 0, "inf_uti": 0,
        "excl_hemorrhage": 0, "excl_cardiogenic": 0
    })

    with gzip.open(os.path.join(HOSP, "diagnoses_icd.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            hid = int(r["hadm_id"])
            c = r["icd_code"].strip().upper()
            v = r["icd_version"]
            if v == "9":
                if c in ("99591", "99592", "78552") or c.startswith("038"): sepsis_hadms.add(hid)
                if c == "78552": septic_shock_hadms.add(hid)
                if c.startswith("428"): comorb[hid]["chf"] = 1
                if c.startswith("585"): comorb[hid]["ckd"] = 1
                if c.startswith(("5712", "5715", "5716")): comorb[hid]["cirrhosis"] = 1
                if c.startswith(("491", "492", "496")): comorb[hid]["copd"] = 1
                if c.startswith("250"): comorb[hid]["diabetes"] = 1
                if c.startswith(("401", "402", "403", "404", "405")): comorb[hid]["hypertension"] = 1
                if c.startswith(("14", "15", "16", "17", "18", "19", "20")): comorb[hid]["malignancy"] = 1
                if c.startswith(("480", "481", "482", "483", "485", "486", "507")): comorb[hid]["inf_pulm"] = 1
                if c.startswith(("567", "540", "562", "575", "5770")): comorb[hid]["inf_abd"] = 1
                if c.startswith(("5990", "590")): comorb[hid]["inf_uti"] = 1
                if c == "78551": comorb[hid]["excl_cardiogenic"] = 1
                if c == "78559": comorb[hid]["excl_hemorrhage"] = 1
            else:
                if c.startswith(("A40", "A41", "R652")): sepsis_hadms.add(hid)
                if c == "R6521": septic_shock_hadms.add(hid)
                if c.startswith("I50"): comorb[hid]["chf"] = 1
                if c.startswith("N18"): comorb[hid]["ckd"] = 1
                if c.startswith(("K703", "K74")): comorb[hid]["cirrhosis"] = 1
                if c.startswith("J44"): comorb[hid]["copd"] = 1
                if c.startswith(("E10", "E11")): comorb[hid]["diabetes"] = 1
                if c.startswith(("I10", "I11", "I12", "I13", "I15")): comorb[hid]["hypertension"] = 1
                if c.startswith(("C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9")): comorb[hid]["malignancy"] = 1
                if c.startswith(("J12", "J13", "J14", "J15", "J16", "J18", "J69")): comorb[hid]["inf_pulm"] = 1
                if c.startswith(("K65", "K35", "K57", "K81", "K85")): comorb[hid]["inf_abd"] = 1
                if c.startswith(("N390", "N10")): comorb[hid]["inf_uti"] = 1
                if c == "R570": comorb[hid]["excl_cardiogenic"] = 1
                if c == "R571": comorb[hid]["excl_hemorrhage"] = 1

    first_stays = {}
    with gzip.open(os.path.join(ICU, "icustays.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            sid, hid = int(r["subject_id"]), int(r["hadm_id"])
            if hid not in sepsis_hadms:
                continue
            pinfo = patients.get(sid)
            if not pinfo or pinfo["age"] < 18:
                continue
            intime = parse_dt(r["intime"])
            los = float(r["los"]) if r["los"] else 0.0
            if sid not in first_stays or intime < first_stays[sid]["intime"]:
                first_stays[sid] = {
                    "stay_id": int(r["stay_id"]),
                    "subject_id": sid,
                    "hadm_id": hid,
                    "intime": intime,
                    "icu_los_days": los,
                    "septic_shock_icd": 1 if hid in septic_shock_hadms else 0,
                }

    stay_map = {v["stay_id"]: v for v in first_stays.values() if v["icu_los_days"] >= 0.25}
    stay_ids_set = set(stay_map.keys())
    hadm_to_stay = {v["hadm_id"]: k for k, v in stay_map.items()}
    hadm_ids_set = set(hadm_to_stay.keys())
    stay_intime_ts = {k: pd.Timestamp(v["intime"]) for k, v in stay_map.items()}
    print(f"[1/5] Base Sepsis ICU stays: {len(stay_map):,} ({time.time()-t_start:.1f}s)", flush=True)

    # 2. Inputevents (Pandas C-engine chunked)
    vaso_ids = {221906, 221289, 229617, 222315, 221749, 229630, 229632, 221662}
    resus_cats = {"02-Fluids (Crystalloids)", "03-IV Fluid Bolus", "04-Fluids (Colloids)"}
    cryst_bal_ids = {225828, 225825, 225827, 229597}
    ns_ids = {225158}
    alb_ids = {220861, 220862, 220863, 220864}

    fluid_resus_6h = defaultdict(float)
    fluid_resus_24h = defaultdict(float)
    fluid_total_24h = defaultdict(float)
    fluid_pre_icu = defaultdict(float)
    bal_cryst_24h = defaultdict(float)
    ns_24h = defaultdict(float)
    alb_24h = defaultdict(float)
    vaso_first_h = {}
    weight_kg = {}

    inp_cols = ["stay_id", "starttime", "itemid", "amount", "amountuom", "ordercategoryname", "patientweight", "statusdescription"]
    for ch in pd.read_csv(os.path.join(ICU, "inputevents.csv.gz"), usecols=inp_cols, chunksize=1_000_000, low_memory=False):
        ch = ch[ch["stay_id"].isin(stay_ids_set) & (ch["statusdescription"] != "Rewritten")]
        if ch.empty:
            continue
        # Weight
        wdf = ch[["stay_id", "patientweight"]].dropna()
        wdf = wdf[(wdf["patientweight"] >= 30) & (wdf["patientweight"] <= 250)].drop_duplicates("stay_id")
        for st, w in zip(wdf["stay_id"].values, wdf["patientweight"].values):
            if st not in weight_kg:
                weight_kg[int(st)] = float(w)

        st_ts = pd.to_datetime(ch["starttime"], errors="coerce")
        in_ts = ch["stay_id"].map(stay_intime_ts)
        dt_h = (st_ts - in_ts).dt.total_seconds() / 3600.0
        ch = ch.assign(dt_h=dt_h)

        # Vasopressors
        vdf = ch[ch["itemid"].isin(vaso_ids) & (ch["dt_h"] >= -2.0) & (ch["dt_h"] <= 24.0)]
        if not vdf.empty:
            vmin = vdf.groupby("stay_id")["dt_h"].min()
            for st, t in vmin.items():
                st = int(st)
                if st not in vaso_first_h or t < vaso_first_h[st]:
                    vaso_first_h[st] = float(t)

        # Fluids in mL
        fdf = ch[ch["amountuom"].isin(["mL", "ml"]) & (ch["amount"] > 0) & (ch["amount"] <= 10000)]
        if not fdf.empty:
            pre = fdf[fdf["ordercategoryname"] == "16-Pre Admission/Non-ICU"].groupby("stay_id")["amount"].sum()
            for st, v in pre.items(): fluid_pre_icu[int(st)] += float(v)

            f24 = fdf[(fdf["dt_h"] >= 0.0) & (fdf["dt_h"] <= 24.0)]
            for st, v in f24.groupby("stay_id")["amount"].sum().items(): fluid_total_24h[int(st)] += float(v)
            for st, v in f24[f24["itemid"].isin(cryst_bal_ids)].groupby("stay_id")["amount"].sum().items(): bal_cryst_24h[int(st)] += float(v)
            for st, v in f24[f24["itemid"].isin(ns_ids)].groupby("stay_id")["amount"].sum().items(): ns_24h[int(st)] += float(v)
            for st, v in f24[f24["itemid"].isin(alb_ids)].groupby("stay_id")["amount"].sum().items(): alb_24h[int(st)] += float(v)

            rf24 = f24[f24["ordercategoryname"].isin(resus_cats)]
            for st, v in rf24.groupby("stay_id")["amount"].sum().items(): fluid_resus_24h[int(st)] += float(v)
            rf6 = rf24[rf24["dt_h"] <= 6.0]
            for st, v in rf6.groupby("stay_id")["amount"].sum().items(): fluid_resus_6h[int(st)] += float(v)

    print(f"[2/5] Inputevents done ({time.time()-t_start:.1f}s)", flush=True)

    # 3. Outputevents
    uo_6h = defaultdict(float)
    uo_24h = defaultdict(float)
    for ch in pd.read_csv(os.path.join(ICU, "outputevents.csv.gz"), usecols=["stay_id", "charttime", "value"], chunksize=1_000_000):
        ch = ch[ch["stay_id"].isin(stay_ids_set)]
        if ch.empty:
            continue
        ch["value"] = pd.to_numeric(ch["value"], errors="coerce")
        ch = ch[(ch["value"] > 0) & (ch["value"] <= 5000)]
        dt_h = (pd.to_datetime(ch["charttime"], errors="coerce") - ch["stay_id"].map(stay_intime_ts)).dt.total_seconds() / 3600.0
        ch = ch.assign(dt_h=dt_h)
        c24 = ch[(ch["dt_h"] >= 0.0) & (ch["dt_h"] <= 24.0)]
        for st, v in c24.groupby("stay_id")["value"].sum().items(): uo_24h[int(st)] += float(v)
        for st, v in c24[c24["dt_h"] <= 6.0].groupby("stay_id")["value"].sum().items(): uo_6h[int(st)] += float(v)

    print(f"[3/5] Outputevents done ({time.time()-t_start:.1f}s)", flush=True)

    # 4. Labevents (Pandas C-engine chunked on 18 target itemids)
    lab_map = {
        50813: "lactate", 50912: "creatinine", 51006: "bun", 50862: "albumin",
        50902: "chloride", 50806: "chloride", 50983: "sodium", 50971: "potassium",
        50882: "bicarbonate", 51301: "wbc", 51222: "hemoglobin", 50811: "hemoglobin",
        51221: "hematocrit", 51265: "platelets", 50885: "bilirubin",
        50820: "ph", 50821: "pao2", 50802: "base_excess", 50931: "glucose", 50809: "glucose",
    }
    lab_ids_set = set(lab_map.keys())
    base_labs = defaultdict(dict)
    peak_cr_7d = {}

    chunk_i = 0
    for ch in pd.read_csv(
        os.path.join(HOSP, "labevents.csv.gz"),
        usecols=["hadm_id", "itemid", "charttime", "valuenum"],
        dtype={"itemid": "int32", "valuenum": "float32"},
        chunksize=4_000_000,
    ):
        chunk_i += 1
        ch = ch[ch["itemid"].isin(lab_ids_set) & ch["hadm_id"].isin(hadm_ids_set) & ch["valuenum"].notna()]
        if ch.empty:
            continue
        st_ser = ch["hadm_id"].astype("int64").map(hadm_to_stay)
        dt_h = (pd.to_datetime(ch["charttime"], errors="coerce") - st_ser.map(stay_intime_ts)).dt.total_seconds() / 3600.0
        ch = ch.assign(stay_id=st_ser, dt_h=dt_h)

        # Baseline [-12h, +6h]
        b = ch[(ch["dt_h"] >= -12.0) & (ch["dt_h"] <= 6.0)]
        if not b.empty:
            for st, iid, dh, val in zip(b["stay_id"].values, b["itemid"].values, b["dt_h"].values, b["valuenum"].values):
                lname = lab_map[int(iid)]
                dist = abs(float(dh))
                prev = base_labs[int(st)].get(lname)
                if prev is None or dist < prev[0]:
                    base_labs[int(st)][lname] = (dist, float(val))

        # 7d peak creatinine
        cr = ch[(ch["itemid"] == 50912) & (ch["dt_h"] >= 12.0) & (ch["dt_h"] <= 168.0)]
        if not cr.empty:
            for st, val in cr.groupby("stay_id")["valuenum"].max().items():
                st = int(st)
                if st not in peak_cr_7d or float(val) > peak_cr_7d[st]:
                    peak_cr_7d[st] = float(val)

    print(f"[4/5] Labevents done ({chunk_i} chunks, {time.time()-t_start:.1f}s)", flush=True)

    # 5. Chartevents (Pandas C-engine chunked on 16 target itemids)
    vital_map = {
        220045: "hr",
        220050: "sbp", 220179: "sbp",
        220051: "dbp", 220180: "dbp",
        220052: "map", 220181: "map", 225312: "map",
        220210: "rr", 224690: "rr",
        220277: "spo2",
        223761: "temp_f", 223762: "temp_c",
        223835: "fio2",
        226512: "wt_kg", 226531: "wt_lbs",
    }
    ce_ids_set = set(vital_map.keys())
    base_vitals = defaultdict(dict)
    hypotension_0_6h = defaultdict(int)
    min_map_0_6h = {}

    ce_chunks = 0
    for ch in pd.read_csv(
        os.path.join(ICU, "chartevents.csv.gz"),
        usecols=["stay_id", "charttime", "itemid", "valuenum"],
        dtype={"stay_id": "int32", "itemid": "int32", "valuenum": "float32"},
        chunksize=5_000_000,
    ):
        ce_chunks += 1
        ch = ch[ch["stay_id"].isin(stay_ids_set) & ch["itemid"].isin(ce_ids_set) & ch["valuenum"].notna()]
        if ch.empty:
            continue
        dt_h = (pd.to_datetime(ch["charttime"], errors="coerce") - ch["stay_id"].map(stay_intime_ts)).dt.total_seconds() / 3600.0
        # Only need [-6h, +6h]
        ch = ch[(dt_h >= -6.0) & (dt_h <= 6.0)].assign(dt_h=dt_h[(dt_h >= -6.0) & (dt_h <= 6.0)])
        if ch.empty:
            continue

        for st, iid, dh, val in zip(ch["stay_id"].values, ch["itemid"].values, ch["dt_h"].values, ch["valuenum"].values):
            st = int(st)
            val = float(val)
            dh = float(dh)
            vname = vital_map[int(iid)]

            if vname == "hr" and not (20 <= val <= 250): continue
            if vname == "sbp" and not (30 <= val <= 280): continue
            if vname == "dbp" and not (15 <= val <= 200): continue
            if vname == "map" and not (20 <= val <= 220): continue
            if vname == "rr" and not (4 <= val <= 70): continue
            if vname == "spo2" and not (50 <= val <= 100): continue
            if vname == "temp_f":
                val = (val - 32.0) * 5.0 / 9.0
                vname = "temp_c"
            if vname == "temp_c" and not (30 <= val <= 43): continue
            if vname == "fio2":
                if val <= 1.0: val *= 100.0
                if not (21 <= val <= 100): continue
            if vname == "wt_lbs":
                val = val * 0.453592
                vname = "wt_kg"
            if vname == "wt_kg":
                if 30 <= val <= 250 and st not in weight_kg:
                    weight_kg[st] = val
                continue

            if 0.0 <= dh <= 6.0:
                if vname == "map":
                    if st not in min_map_0_6h or val < min_map_0_6h[st]:
                        min_map_0_6h[st] = val
                    if val < 65.0:
                        hypotension_0_6h[st] += 1
                elif vname == "sbp" and val < 90.0:
                    hypotension_0_6h[st] += 1

            if -6.0 <= dh <= 2.0:
                dist = abs(dh)
                prev = base_vitals[st].get(vname)
                if prev is None or dist < prev[0]:
                    base_vitals[st][vname] = (dist, val)

        if ce_chunks % 20 == 0:
            print(f"  chartevents progress: {ce_chunks*5}M rows ({time.time()-t_start:.1f}s)", flush=True)

    print(f"[5/5] Chartevents done ({ce_chunks} chunks, {time.time()-t_start:.1f}s)", flush=True)

    # 6. Assemble analytic DataFrame
    rows = []
    for st, info in stay_map.items():
        sid, hid = info["subject_id"], info["hadm_id"]
        pinfo = patients[sid]
        ainfo = adms.get(hid, {})
        cinfo = comorb[hid]
        bv = {k: v[1] for k, v in base_vitals[st].items()}
        bl = {k: v[1] for k, v in base_labs[st].items()}

        has_vaso_24h = 1 if st in vaso_first_h else 0
        has_hypo_6h = 1 if hypotension_0_6h[st] >= 1 else 0
        if not (has_vaso_24h or has_hypo_6h):
            continue

        death_dt = ainfo.get("deathtime") or pinfo.get("dod")
        mort_28d, mort_90d = 0, 0
        if death_dt and info["intime"]:
            days_to_death = (death_dt - info["intime"]).total_seconds() / 86400.0
            if days_to_death <= 28.0: mort_28d = 1
            if days_to_death <= 90.0: mort_90d = 1
        elif ainfo.get("hosp_mort") == 1:
            mort_28d, mort_90d = 1, 1

        cr0 = bl.get("creatinine")
        cr7 = peak_cr_7d.get(st)
        aki_prog_7d = np.nan
        if cr0 is not None and cr7 is not None and cr0 > 0:
            aki_prog_7d = 1 if (cr7 >= cr0 * 1.5 or (cr7 - cr0) >= 0.3) else 0

        sbp, dbp, hr = bv.get("sbp"), bv.get("dbp"), bv.get("hr")
        pp = (sbp - dbp) if (sbp and dbp) else np.nan
        si = (hr / sbp) if (hr and sbp and sbp > 0) else np.nan
        dsi = (hr / dbp) if (hr and dbp and dbp > 0) else np.nan
        bun, cr = bl.get("bun"), bl.get("creatinine")
        bun_cr = (bun / cr) if (bun and cr and cr > 0) else np.nan
        pao2, fio2, spo2 = bl.get("pao2"), bv.get("fio2"), bv.get("spo2")
        pf_ratio = (pao2 / (fio2 / 100.0)) if (pao2 and fio2 and fio2 > 0) else np.nan
        sf_ratio = (spo2 / (fio2 / 100.0)) if (spo2 and fio2 and fio2 > 0) else np.nan

        wt = weight_kg.get(st, np.nan)
        f6 = fluid_resus_6h[st]
        f24 = fluid_resus_24h[st]
        f6_mlkg = (f6 / wt) if (wt and not math.isnan(wt)) else np.nan
        vf = vaso_first_h.get(st, np.nan)

        if (not math.isnan(vf) and vf <= 2.0) and (f6 <= 1000.0):
            tte_arm = 1
        elif (f6 > 1500.0) and (math.isnan(vf) or vf > 2.0):
            tte_arm = 0
        else:
            tte_arm = -1

        rows.append({
            "stay_id": st, "subject_id": sid, "hadm_id": hid, "tte_arm": tte_arm,
            "septic_shock_icd": info["septic_shock_icd"],
            "has_vaso_24h": has_vaso_24h, "has_hypo_6h": has_hypo_6h,
            "vaso_first_h": round(vf, 2) if not math.isnan(vf) else np.nan,
            "fluid_resus_6h_ml": round(f6, 1), "fluid_resus_24h_ml": round(f24, 1),
            "fluid_resus_6h_mlkg": round(f6_mlkg, 2) if not math.isnan(f6_mlkg) else np.nan,
            "fluid_total_24h_ml": round(fluid_total_24h[st], 1),
            "fluid_pre_icu_ml": round(fluid_pre_icu[st], 1),
            "bal_cryst_24h_ml": round(bal_cryst_24h[st], 1),
            "ns_24h_ml": round(ns_24h[st], 1), "alb_24h_ml": round(alb_24h[st], 1),
            "uo_6h_ml": round(uo_6h[st], 1), "uo_24h_ml": round(uo_24h[st], 1),
            "age": pinfo["age"], "sex_male": pinfo["sex_male"],
            "weight_kg": round(wt, 1) if not math.isnan(wt) else np.nan,
            **cinfo,
            "hr": hr, "sbp": sbp, "dbp": dbp, "map": bv.get("map"),
            "min_map_0_6h": min_map_0_6h.get(st, np.nan),
            "pulse_pressure": round(pp, 1) if not math.isnan(pp) else np.nan,
            "shock_index": round(si, 3) if not math.isnan(si) else np.nan,
            "diastolic_shock_index": round(dsi, 3) if not math.isnan(dsi) else np.nan,
            "rr": bv.get("rr"), "spo2": spo2, "fio2": fio2,
            "temp_c": round(bv["temp_c"], 2) if "temp_c" in bv else np.nan,
            "pf_ratio": round(pf_ratio, 1) if not math.isnan(pf_ratio) else np.nan,
            "sf_ratio": round(sf_ratio, 1) if not math.isnan(sf_ratio) else np.nan,
            "lactate": bl.get("lactate"), "creatinine": cr0, "bun": bun,
            "bun_cr_ratio": round(bun_cr, 2) if not math.isnan(bun_cr) else np.nan,
            "albumin": bl.get("albumin"), "chloride": bl.get("chloride"),
            "sodium": bl.get("sodium"), "potassium": bl.get("potassium"),
            "bicarbonate": bl.get("bicarbonate"), "wbc": bl.get("wbc"),
            "hemoglobin": bl.get("hemoglobin"), "hematocrit": bl.get("hematocrit"),
            "platelets": bl.get("platelets"), "bilirubin": bl.get("bilirubin"),
            "ph": bl.get("ph"), "pao2": pao2, "base_excess": bl.get("base_excess"),
            "glucose": bl.get("glucose"),
            "mort_28d": mort_28d, "mort_90d": mort_90d,
            "mort_hosp": ainfo.get("hosp_mort", 0), "aki_prog_7d": aki_prog_7d,
            "icu_los_days": round(info["icu_los_days"], 2),
        })

    df = pd.DataFrame(rows)
    out_csv = str(DERIVED_DIR / "mimic_direction1_tte.csv")
    df.to_csv(out_csv, index=False)

    df_clean = df[(df["excl_cardiogenic"] == 0) & (df["excl_hemorrhage"] == 0)].copy()
    arm1 = df_clean[df_clean["tte_arm"] == 1]
    arm0 = df_clean[df_clean["tte_arm"] == 0]
    arm1_lac = arm1[arm1["lactate"] > 2.0]
    arm0_lac = arm0[arm0["lactate"] > 2.0]

    print("\n" + "=" * 72, flush=True)
    print(f"EXTRACTION COMPLETE: {len(df):,} Sepsis Hypotension/Shock ICU stays", flush=True)
    print(f"After excluding cardiogenic/hemorrhagic shock: {len(df_clean):,}", flush=True)
    print(f"  TTE Arm 1 (Early Vaso <=2h + Restrictive <=1000mL): n = {len(arm1):,} (Lactate>2: n = {len(arm1_lac):,})", flush=True)
    print(f"  TTE Arm 0 (Liberal >1500mL + No/Delayed Vaso):      n = {len(arm0):,} (Lactate>2: n = {len(arm0_lac):,})", flush=True)
    print(f"  Intermediate grey zone (for continuous/CCW):        n = {(df_clean['tte_arm']==-1).sum():,}", flush=True)
    print("=" * 72, flush=True)

    t1_vars = [
        ("age", "cont"), ("sex_male", "bin"), ("weight_kg", "cont"),
        ("chf", "bin"), ("ckd", "bin"), ("cirrhosis", "bin"), ("copd", "bin"), ("diabetes", "bin"),
        ("inf_pulm", "bin"), ("inf_abd", "bin"), ("inf_uti", "bin"),
        ("map", "cont"), ("sbp", "cont"), ("dbp", "cont"), ("hr", "cont"),
        ("shock_index", "cont"), ("diastolic_shock_index", "cont"), ("rr", "cont"), ("sf_ratio", "cont"),
        ("lactate", "cont"), ("creatinine", "cont"), ("bun_cr_ratio", "cont"),
        ("albumin", "cont"), ("chloride", "cont"), ("hemoglobin", "cont"), ("platelets", "cont"), ("bilirubin", "cont"),
        ("fluid_pre_icu_ml", "cont"), ("fluid_resus_6h_ml", "cont"), ("fluid_resus_24h_ml", "cont"),
        ("uo_24h_ml", "cont"), ("mort_28d", "bin"), ("mort_90d", "bin"), ("mort_hosp", "bin"), ("aki_prog_7d", "bin")
    ]

    t1_rows = []
    for col, vtype in t1_vars:
        s1 = arm1[col].dropna()
        s0 = arm0[col].dropna()
        miss_pct = round(100.0 * df_clean[df_clean["tte_arm"].isin([0, 1])][col].isna().mean(), 1)
        if vtype == "cont":
            m1, sd1 = s1.mean(), s1.std()
            m0, sd0 = s0.mean(), s0.std()
            smd = (m1 - m0) / math.sqrt((sd1**2 + sd0**2) / 2.0) if (sd1 > 0 or sd0 > 0) else 0.0
            str1 = f"{s1.median():.1f} ({s1.quantile(0.25):.1f}-{s1.quantile(0.75):.1f})" if len(s1) else "NA"
            str0 = f"{s0.median():.1f} ({s0.quantile(0.25):.1f}-{s0.quantile(0.75):.1f})" if len(s0) else "NA"
        else:
            p1, p0 = s1.mean(), s0.mean()
            denom = math.sqrt((p1*(1-p1) + p0*(1-p0)) / 2.0)
            smd = (p1 - p0) / denom if denom > 0 else 0.0
            str1 = f"{int(s1.sum())} ({100*p1:.1f}%)" if len(s1) else "NA"
            str0 = f"{int(s0.sum())} ({100*p0:.1f}%)" if len(s0) else "NA"
        t1_rows.append({
            "Variable": col,
            "Missing_%": miss_pct,
            f"Arm1_EarlyVaso (n={len(arm1)})": str1,
            f"Arm0_LiberalFluid (n={len(arm0)})": str0,
            "SMD": round(smd, 3),
        })

    t1_df = pd.DataFrame(t1_rows)
    out_t1 = str(RESULTS_DIR / "mimic_table1_baseline.csv")
    t1_df.to_csv(out_t1, index=False)

    print("\n--- MIMIC-IV 3.1 Baseline Table 1 ---", flush=True)
    print(t1_df.to_string(index=False), flush=True)
    print(f"\nSaved wide table: {out_csv}", flush=True)
    print(f"Saved Table 1:    {out_t1}", flush=True)
    print(f"Total runtime:    {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
