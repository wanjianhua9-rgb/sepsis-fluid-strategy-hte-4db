#!/usr/bin/env python3
"""
Step 3a: External Validation Cohort Extraction (Design B1: Pure Septic Shock)
  1. eICU-CRD 2.0 (US Multicenter, with hospital-level I/O completeness QC)
  2. SICdb 1.0.8  (Austria European High-Resolution ICU)

Outputs (aligned 1:1 with MIMIC-IV 3.1 Design B1 schema):
  - eicu_direction1_tte.csv
  - sicdb_direction1_tte.csv
"""

import os
import gzip
import csv
import time
import math
from collections import defaultdict
import numpy as np
import pandas as pd
from _paths import EICU_CRD_DIR, SICDB_DIR, DERIVED_DIR



# ==============================================================================
# 1. eICU-CRD 2.0 EXTRACTION (Design B1 Pure Septic Shock)
# ==============================================================================
def extract_eicu():
    t0 = time.time()
    print("=== [1/2] Extracting eICU-CRD 2.0 (Design B1 Pure Septic Shock) ===", flush=True)
    root = str(EICU_CRD_DIR)

    # 1a. Sepsis & infection site & exclusions from diagnosis.csv.gz
    sepsis_ids = set()
    diag_flags = defaultdict(lambda: {
        "chf": 0, "ckd": 0, "cirrhosis": 0, "copd": 0, "diabetes": 0,
        "hypertension": 0, "malignancy": 0,
        "inf_pulm": 0, "inf_abd": 0, "inf_uti": 0,
        "excl_cardiogenic": 0, "excl_hemorrhage": 0
    })

    with gzip.open(os.path.join(root, "diagnosis.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = int(r["patientunitstayid"])
            ds = r["diagnosisstring"].lower()
            if "sepsis" in ds or "septic" in ds:
                sepsis_ids.add(pid)
            if "pulmonary" in ds or "pneumonia" in ds: diag_flags[pid]["inf_pulm"] = 1
            if "gi" in ds or "abdominal" in ds or "peritonitis" in ds or "cholangitis" in ds: diag_flags[pid]["inf_abd"] = 1
            if "renal" in ds or "uti" in ds or "urinary" in ds or "pyelonephritis" in ds: diag_flags[pid]["inf_uti"] = 1
            if "cardiogenic shock" in ds: diag_flags[pid]["excl_cardiogenic"] = 1
            if "hemorrhagic shock" in ds or "hypovolemic shock|hemorrhage" in ds: diag_flags[pid]["excl_hemorrhage"] = 1

    # 1b. Patient demographics (first ICU stay per uniquepid, adult, LOS>=6h)
    first_stays = {}
    with gzip.open(os.path.join(root, "patient.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = int(r["patientunitstayid"])
            if pid not in sepsis_ids:
                continue
            age_s = r["age"].strip()
            age = 90 if age_s == "> 89" else (int(age_s) if age_s.isdigit() else 0)
            if age < 18:
                continue
            los_min = float(r["unitdischargeoffset"]) if r["unitdischargeoffset"] else 0.0
            if los_min < 360:
                continue
            upid = r["uniquepid"]
            visit_num = int(r["unitvisitnumber"]) if r["unitvisitnumber"].isdigit() else 1
            if upid not in first_stays or visit_num < first_stays[upid]["visit_num"]:
                apdx = r["apacheadmissiondx"].lower()
                if "pulmonary" in apdx or "pneumonia" in apdx: diag_flags[pid]["inf_pulm"] = 1
                if "gi" in apdx or "abdominal" in apdx: diag_flags[pid]["inf_abd"] = 1
                if "renal" in apdx or "uti" in apdx or "urinary" in apdx: diag_flags[pid]["inf_uti"] = 1
                hosp_off = float(r["hospitaldischargeoffset"]) if r["hospitaldischargeoffset"] else los_min
                expired = 1 if r["hospitaldischargestatus"] == "Expired" else 0
                mort_28d = 1 if (expired == 1 and hosp_off <= 28 * 1440) else 0
                wt = float(r["admissionweight"]) if r["admissionweight"] else np.nan
                if not (30 <= wt <= 250):
                    wt = np.nan
                first_stays[upid] = {
                    "stay_id": pid, "visit_num": visit_num,
                    "hospital_id": int(r["hospitalid"]),
                    "age": age, "sex_male": 1 if r["gender"] == "Male" else 0,
                    "weight_kg": wt,
                    "mort_hosp": expired, "mort_28d": mort_28d,
                    "icu_los_days": round(los_min / 1440.0, 2),
                }

    stays = {v["stay_id"]: v for v in first_stays.values()}
    stay_set = set(stays.keys())
    print(f"  Adult first Sepsis ICU stays: {len(stays):,} ({time.time()-t0:.1f}s)", flush=True)

    # 1c. Past history comorbidities
    with gzip.open(os.path.join(root, "pastHistory.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = int(r["patientunitstayid"])
            if pid not in stay_set:
                continue
            p = (r["pasthistorypath"] + " " + r["pasthistoryvalue"]).lower()
            if "chf" in p or "congestive heart failure" in p: diag_flags[pid]["chf"] = 1
            if "renal insufficiency" in p or "renal failure" in p or "dialysis" in p: diag_flags[pid]["ckd"] = 1
            if "cirrhosis" in p or "hepatic failure" in p: diag_flags[pid]["cirrhosis"] = 1
            if "copd" in p: diag_flags[pid]["copd"] = 1
            if "diabetes" in p: diag_flags[pid]["diabetes"] = 1
            if "hypertension" in p: diag_flags[pid]["hypertension"] = 1
            if "cancer" in p or "leukemia" in p or "lymphoma" in p or "metastases" in p: diag_flags[pid]["malignancy"] = 1

    # 1d. Vasopressor timing from infusionDrug.csv.gz (keep only has_vaso_24h == 1 for Design B1!)
    vaso_kws = ("norepinephrine", "levophed", "epinephrine", "vasopressin", "phenylephrine", "neosynephrine", "dopamine")
    vaso_first_h = {}
    with gzip.open(os.path.join(root, "infusionDrug.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = int(r["patientunitstayid"])
            if pid not in stay_set:
                continue
            if any(k in r["drugname"].lower() for k in vaso_kws):
                try:
                    off_h = float(r["infusionoffset"]) / 60.0
                except ValueError:
                    continue
                if -2.0 <= off_h <= 24.0:
                    if pid not in vaso_first_h or off_h < vaso_first_h[pid]:
                        vaso_first_h[pid] = off_h

    shock_set = set(vaso_first_h.keys())
    print(f"  Pure Septic Shock (vasopressor <=24h): {len(shock_set):,} ({time.time()-t0:.1f}s)", flush=True)

    # 1e. IntakeOutput (0-6h & 0-24h) + Hospital-level I/O completeness QC
    intake_6h = defaultdict(float)
    intake_24h = defaultdict(float)
    uo_24h = defaultdict(float)
    io_recorded = set()

    for ch in pd.read_csv(
        os.path.join(root, "intakeOutput.csv.gz"),
        usecols=["patientunitstayid", "intakeoutputoffset", "intaketotal", "outputtotal"],
        chunksize=2_000_000,
    ):
        ch = ch[ch["patientunitstayid"].isin(shock_set)]
        if ch.empty:
            continue
        # Deduplicate per (stay, offset) since eICU intakeOutput repeats intaketotal across cellpath rows!
        ch = ch.drop_duplicates(subset=["patientunitstayid", "intakeoutputoffset"])
        for pid, off, itot, otot in zip(ch["patientunitstayid"].values, ch["intakeoutputoffset"].values, ch["intaketotal"].values, ch["outputtotal"].values):
            pid = int(pid)
            io_recorded.add(pid)
            if 0 <= off <= 1440:
                if pd.notna(itot) and 0 < itot <= 15000:
                    intake_24h[pid] += float(itot)
                    if off <= 360:
                        intake_6h[pid] += float(itot)
                if pd.notna(otot) and 0 < otot <= 15000:
                    uo_24h[pid] += float(otot)

    # Hospital QC: keep hospitals where >=80% of shock patients have >0 intake in 24h
    hosp_tot = defaultdict(int)
    hosp_pos = defaultdict(int)
    for pid in shock_set:
        hid = stays[pid]["hospital_id"]
        hosp_tot[hid] += 1
        if intake_24h[pid] > 0:
            hosp_pos[hid] += 1
    good_hosps = {h for h, tot in hosp_tot.items() if tot >= 5 and (hosp_pos[h] / tot) >= 0.80}
    qc_shock_set = {pid for pid in shock_set if stays[pid]["hospital_id"] in good_hosps}
    print(f"  After Hospital I/O QC (>=80% completeness): {len(qc_shock_set):,} stays across {len(good_hosps)} hospitals ({time.time()-t0:.1f}s)", flush=True)

    # 1f. Baseline Labs ([-12h, +6h])
    lab_aliases = {
        "lactate": "lactate", "creatinine": "creatinine", "bun": "bun",
        "chloride": "chloride", "sodium": "sodium", "potassium": "potassium",
        "bicarbonate": "bicarbonate", "hco3": "bicarbonate",
        "wbc x 1000": "wbc", "hgb": "hemoglobin", "platelets x 1000": "platelets",
        "albumin": "albumin", "total bilirubin": "bilirubin",
    }
    base_labs = defaultdict(dict)
    for ch in pd.read_csv(
        os.path.join(root, "lab.csv.gz"),
        usecols=["patientunitstayid", "labresultoffset", "labname", "labresult"],
        chunksize=3_000_000,
    ):
        ch = ch[ch["patientunitstayid"].isin(qc_shock_set) & ch["labresult"].notna()]
        if ch.empty:
            continue
        ch = ch[(ch["labresultoffset"] >= -720) & (ch["labresultoffset"] <= 360)]
        if ch.empty:
            continue
        lname_low = ch["labname"].astype(str).str.lower()
        ch = ch[lname_low.isin(lab_aliases.keys())].assign(lname=lname_low.map(lab_aliases))
        for pid, off, ln, val in zip(ch["patientunitstayid"].values, ch["labresultoffset"].values, ch["lname"].values, ch["labresult"].values):
            pid = int(pid)
            dist = abs(float(off))
            prev = base_labs[pid].get(ln)
            if prev is None or dist < prev[0]:
                base_labs[pid][ln] = (dist, float(val))
    print(f"  eICU labs parsed ({time.time()-t0:.1f}s)", flush=True)

    # 1g. Baseline Vitals ([-120, +120] min) from vitalPeriodic + vitalAperiodic
    base_vitals = defaultdict(dict)
    vp_cols = ["patientunitstayid", "observationoffset", "heartrate", "respiration", "sao2", "temperature", "systemicsystolic", "systemicdiastolic", "systemicmean"]
    for ch in pd.read_csv(os.path.join(root, "vitalPeriodic.csv.gz"), usecols=vp_cols, chunksize=5_000_000):
        ch = ch[ch["patientunitstayid"].isin(qc_shock_set)]
        ch = ch[(ch["observationoffset"] >= -120) & (ch["observationoffset"] <= 120)]
        if ch.empty:
            continue
        ch["abs_off"] = ch["observationoffset"].abs()
        ch = ch.sort_values("abs_off")
        for pid, grp in ch.groupby("patientunitstayid"):
            pid = int(pid)
            for src, dst, lo, hi in [
                ("heartrate", "hr", 20, 250), ("respiration", "rr", 4, 70), ("sao2", "spo2", 50, 100),
                ("temperature", "temp_c", 30, 43), ("systemicsystolic", "sbp", 30, 280),
                ("systemicdiastolic", "dbp", 15, 200), ("systemicmean", "map", 20, 220)
            ]:
                if dst in base_vitals[pid]:
                    continue
                s = grp[src].dropna()
                s = s[(s >= lo) & (s <= hi)]
                if not s.empty:
                    base_vitals[pid][dst] = float(s.iloc[0])

    va_cols = ["patientunitstayid", "observationoffset", "noninvasivesystolic", "noninvasivediastolic", "noninvasivemean"]
    for ch in pd.read_csv(os.path.join(root, "vitalAperiodic.csv.gz"), usecols=va_cols, chunksize=3_000_000):
        ch = ch[ch["patientunitstayid"].isin(qc_shock_set)]
        ch = ch[(ch["observationoffset"] >= -120) & (ch["observationoffset"] <= 120)]
        if ch.empty:
            continue
        ch["abs_off"] = ch["observationoffset"].abs()
        ch = ch.sort_values("abs_off")
        for pid, grp in ch.groupby("patientunitstayid"):
            pid = int(pid)
            for src, dst, lo, hi in [
                ("noninvasivesystolic", "sbp", 30, 280), ("noninvasivediastolic", "dbp", 15, 200), ("noninvasivemean", "map", 20, 220)
            ]:
                if dst in base_vitals[pid]:
                    continue
                s = grp[src].dropna()
                s = s[(s >= lo) & (s <= hi)]
                if not s.empty:
                    base_vitals[pid][dst] = float(s.iloc[0])
    print(f"  eICU vitals parsed ({time.time()-t0:.1f}s)", flush=True)

    # Assemble eICU Design B1 DataFrame
    rows = []
    for pid in qc_shock_set:
        st = stays[pid]
        fl = diag_flags[pid]
        if fl["excl_cardiogenic"] or fl["excl_hemorrhage"]:
            continue
        bv = base_vitals[pid]
        bl = {k: v[1] for k, v in base_labs[pid].items()}
        vf = vaso_first_h[pid]
        f6 = intake_6h[pid]
        f24 = intake_24h[pid]

        if vf <= 2.0 and f6 <= 1000.0:
            tte_arm = 1
        elif vf > 2.0 and f6 > 1500.0:
            tte_arm = 0
        else:
            tte_arm = -1

        sbp, dbp, hr = bv.get("sbp"), bv.get("dbp"), bv.get("hr")
        si = (hr / sbp) if (hr and sbp and sbp > 0) else np.nan
        dsi = (hr / dbp) if (hr and dbp and dbp > 0) else np.nan
        bun, cr = bl.get("bun"), bl.get("creatinine")
        bun_cr = (bun / cr) if (bun and cr and cr > 0) else np.nan

        rows.append({
            "stay_id": pid, "hospital_id": st["hospital_id"], "tte_arm": tte_arm,
            "vaso_first_h": round(vf, 2),
            "fluid_resus_6h_ml": round(f6, 1), "fluid_resus_24h_ml": round(f24, 1),
            "fluid_pre_icu_ml": 0.0,  # not separately charted in eICU
            "uo_24h_ml": round(uo_24h[pid], 1),
            "age": st["age"], "sex_male": st["sex_male"], "weight_kg": st["weight_kg"],
            **fl,
            "hr": hr, "sbp": sbp, "dbp": dbp, "map": bv.get("map"),
            "shock_index": round(si, 3) if not math.isnan(si) else np.nan,
            "diastolic_shock_index": round(dsi, 3) if not math.isnan(dsi) else np.nan,
            "rr": bv.get("rr"), "spo2": bv.get("spo2"), "temp_c": bv.get("temp_c"),
            "lactate": bl.get("lactate"), "creatinine": cr, "bun": bun,
            "bun_cr_ratio": round(bun_cr, 2) if not math.isnan(bun_cr) else np.nan,
            "chloride": bl.get("chloride"), "sodium": bl.get("sodium"),
            "potassium": bl.get("potassium"), "bicarbonate": bl.get("bicarbonate"),
            "wbc": bl.get("wbc"), "hemoglobin": bl.get("hemoglobin"),
            "platelets": bl.get("platelets"), "albumin": bl.get("albumin"),
            "bilirubin": bl.get("bilirubin"),
            "mort_28d": st["mort_28d"], "mort_hosp": st["mort_hosp"],
            "icu_los_days": st["icu_los_days"],
        })

    df = pd.DataFrame(rows)
    out_path = str(DERIVED_DIR / "eicu_direction1_tte.csv")
    df.to_csv(out_path, index=False)
    a1 = df[df["tte_arm"] == 1]
    a0 = df[df["tte_arm"] == 0]
    print(f"eICU DONE ({time.time()-t0:.1f}s) -> Total pure shock: {len(df):,} | Design B1 Arm1={len(a1):,} (mort28={100*a1['mort_28d'].mean():.1f}%, 6h={a1['fluid_resus_6h_ml'].median():.0f}mL) vs Arm0={len(a0):,} (mort28={100*a0['mort_28d'].mean():.1f}%, 6h={a0['fluid_resus_6h_ml'].median():.0f}mL)", flush=True)


# ==============================================================================
# 2. SICdb 1.0.8 EXTRACTION (Austria European Pure Septic Shock)
# ==============================================================================
def extract_sicdb():
    t0 = time.time()
    print("\n=== [2/2] Extracting SICdb 1.0.8 (Austria Pure Septic Shock) ===", flush=True)
    root = str(SICDB_DIR)

    # 2a. Map laboratory IDs dynamically from d_references
    lab_id_map = {}
    with gzip.open(os.path.join(root, "d_references.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            if r["ReferenceName"] != "Laboratory":
                continue
            gid = int(r["ReferenceGlobalID"])
            v = r["ReferenceValue"].lower()
            if "liquor" in v or "punktat" in v or "urin" in v or "harn" in v:
                continue
            if "lactat" in v or "laktat" in v: lab_id_map[gid] = "lactate"
            elif "kreatinin" in v or "creatinin" in v: lab_id_map[gid] = "creatinine"
            elif "harnstoff" in v and "ausscheid" not in v: lab_id_map[gid] = "bun"
            elif "chlorid" in v: lab_id_map[gid] = "chloride"
            elif "natrium" in v: lab_id_map[gid] = "sodium"
            elif "kalium" in v: lab_id_map[gid] = "potassium"
            elif "bicarbonat" in v or "bikarbonat" in v or "hco3" in v: lab_id_map[gid] = "bicarbonate"
            elif "leukozyt" in v or "leukocyt" in v: lab_id_map[gid] = "wbc"
            elif "hämoglobin" in v or "haemoglobin" in v or "hb (" in v: lab_id_map[gid] = "hemoglobin"
            elif "thrombocyt" in v or "thrombozyt" in v: lab_id_map[gid] = "platelets"
            elif "bilirubin (gesamt)" in v: lab_id_map[gid] = "bilirubin"
            elif "albumin" in v: lab_id_map[gid] = "albumin"

    # 2b. Load Sepsis cases from cases.csv.gz (AdmissionFormHasSepsis==1 OR ICD10Main Sepsis/Infection, exclude cardiac surgery)
    cases = {}
    with gzip.open(os.path.join(root, "cases.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            los_s = float(r["TimeOfStay"]) if r["TimeOfStay"] else 0.0
            if los_s < 21600:
                continue
            # Exclude cardiac surgery
            if r.get("HeartSurgeryAdditionalData") not in ("", "0", None):
                continue
            icd = (r.get("ICD10Main") or "").upper()
            txt = (r.get("ICD10MainText") or "").lower()
            has_sep = (r.get("AdmissionFormHasSepsis") == "1") or icd.startswith(("A40", "A41", "R65", "J12", "J13", "J14", "J15", "J18", "K65", "N390", "N10")) or ("sepsis" in txt) or ("septisch" in txt) or ("pneumoni" in txt) or ("peritonit" in txt)
            if not has_sep:
                continue
            age = float(r["AgeOnAdmission"]) if r["AgeOnAdmission"] else 65.0
            if age < 18:
                continue
            wt = float(r["WeightOnAdmission"]) if r["WeightOnAdmission"] else np.nan
            if not (30 <= wt <= 250):
                wt = np.nan
            dead_28d = 0
            if r["OffsetOfDeath"]:
                try:
                    if float(r["OffsetOfDeath"]) <= 28 * 86400:
                        dead_28d = 1
                except ValueError:
                    pass
            cases[int(r["CaseID"])] = {
                "age": age,
                "sex_male": 1 if r.get("Sex") == "735" else 0,  # SICdb Sex encoding verified later
                "weight_kg": wt,
                "inf_pulm": 1 if (icd.startswith(("J12", "J13", "J14", "J15", "J18")) or "pneumoni" in txt) else 0,
                "inf_abd": 1 if (icd.startswith(("K65", "K35", "K57", "K81", "K85")) or "peritonit" in txt or "abdom" in txt) else 0,
                "inf_uti": 1 if (icd.startswith(("N390", "N10")) or "urosepsis" in txt) else 0,
                "mort_28d": dead_28d,
                "icu_los_days": round(los_s / 86400.0, 2),
            }

    case_set = set(cases.keys())
    print(f"  SICdb Sepsis/Severe Infection non-cardiac-surg cases: {len(case_set):,} ({time.time()-t0:.1f}s)", flush=True)

    # 2c. Vasopressor timing (1562 Norepinephrin, 1550 Vasopressin)
    vaso_ids = {1562, 1550}
    vaso_first_h = {}
    for ch in pd.read_csv(os.path.join(root, "medication.csv.gz"), usecols=["CaseID", "DrugID", "Offset"], chunksize=2_000_000):
        ch = ch[ch["CaseID"].isin(case_set) & ch["DrugID"].isin(vaso_ids)]
        if ch.empty:
            continue
        off_h = ch["Offset"] / 3600.0
        ch = ch[(off_h >= -2.0) & (off_h <= 24.0)].assign(off_h=off_h[(off_h >= -2.0) & (off_h <= 24.0)])
        for cid, t in ch.groupby("CaseID")["off_h"].min().items():
            cid = int(cid)
            if cid not in vaso_first_h or float(t) < vaso_first_h[cid]:
                vaso_first_h[cid] = float(t)

    shock_set = set(vaso_first_h.keys())
    print(f"  SICdb Pure Septic Shock (vasopressor <=24h): {len(shock_set):,} ({time.time()-t0:.1f}s)", flush=True)

    # 2d. Labs ([-12h, +6h])
    base_labs = defaultdict(dict)
    lab_keys = set(lab_id_map.keys())
    for ch in pd.read_csv(os.path.join(root, "laboratory.csv.gz"), usecols=["CaseID", "LaboratoryID", "Offset", "LaboratoryValue"], chunksize=3_000_000):
        ch = ch[ch["CaseID"].isin(shock_set) & ch["LaboratoryID"].isin(lab_keys) & ch["LaboratoryValue"].notna()]
        ch = ch[(ch["Offset"] >= -43200) & (ch["Offset"] <= 21600)]
        if ch.empty:
            continue
        for cid, lid, off, val in zip(ch["CaseID"].values, ch["LaboratoryID"].values, ch["Offset"].values, ch["LaboratoryValue"].values):
            cid = int(cid)
            ln = lab_id_map[int(lid)]
            dist = abs(float(off))
            prev = base_labs[cid].get(ln)
            if prev is None or dist < prev[0]:
                base_labs[cid][ln] = (dist, float(val))

    # 2e. Hourly fluids (DataID 2200 = FluidPerHour) + Baseline Vitals (701-710, 719) from data_float_h.csv.gz
    sig_map = {
        701: "sbp", 704: "sbp", 702: "dbp", 705: "dbp", 703: "map", 706: "map",
        707: "hr", 709: "temp_c", 710: "spo2", 719: "rr", 2200: "fluid_h"
    }
    sig_keys = set(sig_map.keys())
    fluid_6h = defaultdict(float)
    fluid_24h = defaultdict(float)
    base_vitals = defaultdict(dict)

    for ch in pd.read_csv(os.path.join(root, "data_float_h.csv.gz"), usecols=["CaseID", "DataID", "Offset", "Val"], chunksize=4_000_000):
        ch = ch[ch["CaseID"].isin(shock_set) & ch["DataID"].isin(sig_keys) & ch["Val"].notna()]
        ch = ch[(ch["Offset"] >= -7200) & (ch["Offset"] <= 86400)]
        if ch.empty:
            continue
        # FluidPerHour (2200)
        fl = ch[(ch["DataID"] == 2200) & (ch["Offset"] >= 0) & (ch["Val"] > 0) & (ch["Val"] <= 5000)]
        if not fl.empty:
            for cid, v in fl.groupby("CaseID")["Val"].sum().items(): fluid_24h[int(cid)] += float(v)
            for cid, v in fl[fl["Offset"] <= 21600].groupby("CaseID")["Val"].sum().items(): fluid_6h[int(cid)] += float(v)

        # Vitals ([-2h, +2h])
        vt = ch[(ch["DataID"] != 2200) & (ch["Offset"] <= 7200)]
        for cid, did, off, val in zip(vt["CaseID"].values, vt["DataID"].values, vt["Offset"].values, vt["Val"].values):
            cid = int(cid)
            vn = sig_map[int(did)]
            dist = abs(float(off))
            prev = base_vitals[cid].get(vn)
            if prev is None or dist < prev[0]:
                base_vitals[cid][vn] = (dist, float(val))

    print(f"  SICdb data_float_h parsed ({time.time()-t0:.1f}s)", flush=True)

    rows = []
    for cid in shock_set:
        c = cases[cid]
        bv = {k: v[1] for k, v in base_vitals[cid].items()}
        bl = {k: v[1] for k, v in base_labs[cid].items()}
        vf = vaso_first_h[cid]
        f6 = fluid_6h[cid]
        f24 = fluid_24h[cid]

        if vf <= 2.0 and f6 <= 1000.0:
            tte_arm = 1
        elif vf > 2.0 and f6 > 1500.0:
            tte_arm = 0
        else:
            tte_arm = -1

        sbp, dbp, hr = bv.get("sbp"), bv.get("dbp"), bv.get("hr")
        si = (hr / sbp) if (hr and sbp and sbp > 0) else np.nan
        dsi = (hr / dbp) if (hr and dbp and dbp > 0) else np.nan
        bun, cr = bl.get("bun"), bl.get("creatinine")
        bun_cr = (bun / cr) if (bun and cr and cr > 0) else np.nan

        rows.append({
            "stay_id": cid, "tte_arm": tte_arm,
            "vaso_first_h": round(vf, 2),
            "fluid_resus_6h_ml": round(f6, 1), "fluid_resus_24h_ml": round(f24, 1),
            "fluid_pre_icu_ml": 0.0,
            "age": c["age"], "sex_male": c["sex_male"], "weight_kg": c["weight_kg"],
            "chf": 0, "ckd": 0, "cirrhosis": 0, "copd": 0, "diabetes": 0, "hypertension": 0, "malignancy": 0,
            "inf_pulm": c["inf_pulm"], "inf_abd": c["inf_abd"], "inf_uti": c["inf_uti"],
            "hr": hr, "sbp": sbp, "dbp": dbp, "map": bv.get("map"),
            "shock_index": round(si, 3) if not math.isnan(si) else np.nan,
            "diastolic_shock_index": round(dsi, 3) if not math.isnan(dsi) else np.nan,
            "rr": bv.get("rr"), "spo2": bv.get("spo2"), "temp_c": bv.get("temp_c"),
            "lactate": bl.get("lactate"), "creatinine": cr, "bun": bun,
            "bun_cr_ratio": round(bun_cr, 2) if not math.isnan(bun_cr) else np.nan,
            "chloride": bl.get("chloride"), "sodium": bl.get("sodium"),
            "potassium": bl.get("potassium"), "bicarbonate": bl.get("bicarbonate"),
            "wbc": bl.get("wbc"), "hemoglobin": bl.get("hemoglobin"),
            "platelets": bl.get("platelets"), "albumin": bl.get("albumin"),
            "bilirubin": bl.get("bilirubin"),
            "mort_28d": c["mort_28d"], "icu_los_days": c["icu_los_days"],
        })

    df = pd.DataFrame(rows)
    out_path = str(DERIVED_DIR / "sicdb_direction1_tte.csv")
    df.to_csv(out_path, index=False)
    a1 = df[df["tte_arm"] == 1]
    a0 = df[df["tte_arm"] == 0]
    print(f"SICdb DONE ({time.time()-t0:.1f}s) -> Total pure shock: {len(df):,} | Design B1 Arm1={len(a1):,} (mort28={100*a1['mort_28d'].mean():.1f}%, 6h={a1['fluid_resus_6h_ml'].median():.0f}mL) vs Arm0={len(a0):,} (mort28={100*a0['mort_28d'].mean():.1f}%, 6h={a0['fluid_resus_6h_ml'].median():.0f}mL)", flush=True)


if __name__ == "__main__":
    extract_eicu()
    extract_sicdb()
