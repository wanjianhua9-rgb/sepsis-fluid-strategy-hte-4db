#!/usr/bin/env python3
"""
Step 0 Feasibility Audit for Direction 1:
Heterogeneous Treatment Effect (HTE) of Early Vasopressor + Restrictive Fluid Strategy
in Sepsis-Induced Hypotension / Septic Shock across 5 ICU Databases.

Read-only audit script. Does not modify any raw database files.
"""

import os
import gzip
import csv
import json
import time
from collections import defaultdict
from datetime import datetime
import numpy as np
from _paths import MIMIC_IV_DIR, EICU_CRD_DIR, SICDB_DIR, HIRID_DIR, NWICU_DIR, RESULTS_DIR



def parse_dt(s):
    if not s:
        return None
    try:
        return datetime.strptime(s, "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return None


def pct(n, d):
    return round(100.0 * n / d, 1) if d else 0.0


def med_iqr(arr):
    if not arr:
        return "NA"
    a = np.array(arr, dtype=float)
    q25, q50, q75 = np.percentile(a, [25, 50, 75])
    return f"{q50:.0f} ({q25:.0f}-{q75:.0f})"


# ==============================================================================
# 1. MIMIC-IV 3.1 AUDIT
# ==============================================================================
def audit_mimic():
    t0 = time.time()
    print("\n" + "=" * 70)
    print("1. AUDITING MIMIC-IV 3.1")
    print("=" * 70)
    root = str(MIMIC_IV_DIR)
    hosp = os.path.join(root, "hosp")
    icu = os.path.join(root, "icu")

    # 1a. Load patients (age, dod)
    patients = {}
    with gzip.open(os.path.join(hosp, "patients.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            patients[r["subject_id"]] = (int(r["anchor_age"]), r["dod"])

    # 1b. Load admissions (hospital_expire_flag, admittime, deathtime)
    adms = {}
    with gzip.open(os.path.join(hosp, "admissions.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            adms[r["hadm_id"]] = (
                r["hospital_expire_flag"] == "1",
                parse_dt(r["admittime"]),
                parse_dt(r["deathtime"]),
            )

    # 1c. Identify sepsis hadm_ids via ICD-9/10 (conservative baseline; Sepsis-3 will be larger)
    sepsis_hadms = set()
    septic_shock_hadms = set()
    with gzip.open(os.path.join(hosp, "diagnoses_icd.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            code = r["icd_code"].strip().upper()
            ver = r["icd_version"]
            if ver == "9":
                if code in ("99591", "99592", "78552") or code.startswith("038"):
                    sepsis_hadms.add(r["hadm_id"])
                if code == "78552":
                    septic_shock_hadms.add(r["hadm_id"])
            else:
                if code.startswith(("A40", "A41", "R652")):
                    sepsis_hadms.add(r["hadm_id"])
                if code == "R6521":
                    septic_shock_hadms.add(r["hadm_id"])

    # 1d. First adult ICU stay per patient with sepsis ICD
    first_stays = {}
    with gzip.open(os.path.join(icu, "icustays.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            sid = r["subject_id"]
            hid = r["hadm_id"]
            if hid not in sepsis_hadms:
                continue
            age, dod = patients.get(sid, (0, ""))
            if age < 18:
                continue
            intime = parse_dt(r["intime"])
            los = float(r["los"]) if r["los"] else 0.0
            if sid not in first_stays or intime < first_stays[sid]["intime"]:
                first_stays[sid] = {
                    "stay_id": r["stay_id"],
                    "hadm_id": hid,
                    "subject_id": sid,
                    "intime": intime,
                    "los": los,
                    "septic_shock": hid in septic_shock_hadms,
                    "hosp_mort": adms.get(hid, (False, None, None))[0],
                    "dod": dod,
                }

    stay_map = {v["stay_id"]: v for v in first_stays.values() if v["los"] >= 0.25}  # >=6h
    hadm_to_stay = {v["hadm_id"]: k for k, v in stay_map.items()}
    print(f"Adult first ICU stays with Sepsis ICD (LOS>=6h): {len(stay_map):,}")
    print(f"  of which Septic Shock ICD: {sum(v['septic_shock'] for v in stay_map.values()):,}")

    # 1e. Scan inputevents for 0-6h & 0-24h fluids + vasopressor timing
    vaso_ids = {"221906", "221289", "229617", "222315", "221749", "229630", "229632", "221662"}
    fluid_cats = {"02-Fluids (Crystalloids)", "03-IV Fluid Bolus", "04-Fluids (Colloids)"}

    fluid_6h = defaultdict(float)
    fluid_24h = defaultdict(float)
    pre_icu_fluid = defaultdict(float)
    first_vaso_h = {}
    weight_kg = {}

    with gzip.open(os.path.join(icu, "inputevents.csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            st = r["stay_id"]
            if st not in stay_map:
                continue
            if r["statusdescription"] == "Rewritten":
                continue
            if st not in weight_kg and r["patientweight"]:
                try:
                    w = float(r["patientweight"])
                    if 30 <= w <= 250:
                        weight_kg[st] = w
                except ValueError:
                    pass
            st_dt = parse_dt(r["starttime"])
            if not st_dt:
                continue
            dt_h = (st_dt - stay_map[st]["intime"]).total_seconds() / 3600.0
            cat = r["ordercategoryname"]
            iid = r["itemid"]

            if iid in vaso_ids and -2.0 <= dt_h <= 24.0:
                if st not in first_vaso_h or dt_h < first_vaso_h[st]:
                    first_vaso_h[st] = dt_h

            if cat == "16-Pre Admission/Non-ICU" and r["amount"] and r["amountuom"] == "mL":
                try:
                    pre_icu_fluid[st] += float(r["amount"])
                except ValueError:
                    pass

            if cat in fluid_cats and r["amount"] and r["amountuom"] in ("mL", "ml"):
                try:
                    amt = float(r["amount"])
                except ValueError:
                    continue
                if amt <= 0 or amt > 10000:
                    continue
                if 0.0 <= dt_h <= 6.0:
                    fluid_6h[st] += amt
                if 0.0 <= dt_h <= 24.0:
                    fluid_24h[st] += amt

    # 1f. Identify shock/vasopressor-or-resuscitation cohort & Strategy A vs B
    # Strategy A (Early Vaso + Restrictive): vaso started <= 2h AND 0-6h fluid <= 1000 mL
    # Strategy B (Liberal/Standard Fluid + Delayed/No Vaso): 0-6h fluid > 1500 mL AND (no vaso in 0-2h)
    vaso_24h_stays = [st for st in stay_map if st in first_vaso_h]
    strat_a = [st for st in stay_map if st in first_vaso_h and first_vaso_h[st] <= 2.0 and fluid_6h[st] <= 1000.0]
    strat_b = [st for st in stay_map if fluid_6h[st] > 1500.0 and (st not in first_vaso_h or first_vaso_h[st] > 2.0)]
    # Sub-cohort of Strategy B who also eventually needed vaso in 24h (pure septic shock)
    strat_b_shock = [st for st in strat_b if st in first_vaso_h]

    print(f"Any vasopressor within 24h: {len(vaso_24h_stays):,} ({pct(len(vaso_24h_stays), len(stay_map))}%)")
    print(f"Pre-ICU fluid recorded (16-Pre Admission): {len(pre_icu_fluid):,} ({pct(len(pre_icu_fluid), len(stay_map))}%)")
    print(f"Weight recorded: {len(weight_kg):,} ({pct(len(weight_kg), len(stay_map))}%)")
    print(f"Strategy A (Early Vaso <=2h & 6h fluid <=1000mL): n={len(strat_a):,}")
    print(f"  6h fluid mL med(IQR): {med_iqr([fluid_6h[s] for s in strat_a])}, 24h: {med_iqr([fluid_24h[s] for s in strat_a])}")
    print(f"  Hosp mortality: {pct(sum(stay_map[s]['hosp_mort'] for s in strat_a), len(strat_a))}%")
    print(f"Strategy B (6h fluid >1500mL & no vaso <=2h): n={len(strat_b):,} (of which vaso in 24h: {len(strat_b_shock):,})")
    print(f"  6h fluid mL med(IQR): {med_iqr([fluid_6h[s] for s in strat_b])}, 24h: {med_iqr([fluid_24h[s] for s in strat_b])}")
    print(f"  Hosp mortality (all B): {pct(sum(stay_map[s]['hosp_mort'] for s in strat_b), len(strat_b))}% | (B w/ vaso): {pct(sum(stay_map[s]['hosp_mort'] for s in strat_b_shock), len(strat_b_shock))}%")

    # 1g. Fast lab coverage check on target stays via labevents (only checking key itemids)
    target_hadms = {stay_map[s]["hadm_id"] for s in set(strat_a + strat_b + vaso_24h_stays)}
    lab_ids = {"50813": "lactate", "50912": "creatinine", "50862": "albumin", "50902": "chloride", "51265": "platelets", "50885": "bilirubin"}
    lab_cov = {k: set() for k in lab_ids.values()}
    lac_gt2 = set()

    # Stream labevents using gzcat for C-speed decompression
    import subprocess
    p = subprocess.Popen(
        ["gzcat", os.path.join(hosp, "labevents.csv.gz")],
        stdout=subprocess.PIPE, text=True, errors="ignore"
    )
    header = p.stdout.readline().strip().split(",")
    idx_hid = header.index("hadm_id")
    idx_iid = header.index("itemid")
    idx_ct = header.index("charttime")
    idx_val = header.index("valuenum")

    for line in p.stdout:
        parts = line.split(",")
        if len(parts) <= idx_val:
            continue
        iid = parts[idx_iid]
        if iid not in lab_ids:
            continue
        hid = parts[idx_hid]
        if hid not in target_hadms:
            continue
        st = hadm_to_stay[hid]
        ct = parse_dt(parts[idx_ct])
        if not ct:
            continue
        dt_h = (ct - stay_map[st]["intime"]).total_seconds() / 3600.0
        if -12.0 <= dt_h <= 12.0:
            lab_cov[lab_ids[iid]].add(st)
            if iid == "50813":
                try:
                    if float(parts[idx_val]) > 2.0:
                        lac_gt2.add(st)
                except ValueError:
                    pass
    p.wait()

    n_tgt = len(target_hadms)
    print(f"Key baseline lab coverage ([-12h, +12h] around ICU admit, n={n_tgt:,}):")
    for name, sset in lab_cov.items():
        print(f"  {name:12s}: {len(sset):,} ({pct(len(sset), n_tgt)}%)")
    print(f"  Lactate > 2.0 mmol/L: {len(lac_gt2):,} ({pct(len(lac_gt2), n_tgt)}%)")
    print(f"MIMIC-IV audit completed in {time.time()-t0:.1f}s")

    return {
        "database": "MIMIC-IV 3.1",
        "sepsis_icu_stays": len(stay_map),
        "vaso_24h": len(vaso_24h_stays),
        "strat_a_n": len(strat_a),
        "strat_b_n": len(strat_b),
        "strat_b_shock_n": len(strat_b_shock),
        "lactate_gt2_n": len(lac_gt2),
        "lab_cov_pct": {k: pct(len(v), n_tgt) for k, v in lab_cov.items()},
    }


# ==============================================================================
# 2. eICU-CRD 2.0 AUDIT
# ==============================================================================
def audit_eicu():
    t0 = time.time()
    print("\n" + "=" * 70)
    print("2. AUDITING eICU-CRD 2.0")
    print("=" * 70)
    root = str(EICU_CRD_DIR)

    # 2a. Load sepsis patientunitstayids from diagnosis + patient
    sepsis_ids = set()
    with gzip.open(os.path.join(root, "diagnosis.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            if "sepsis" in r["diagnosisstring"].lower() or "septic" in r["diagnosisstring"].lower():
                sepsis_ids.add(r["patientunitstayid"])

    stays = {}
    hosp_counts = defaultdict(int)
    with gzip.open(os.path.join(root, "patient.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = r["patientunitstayid"]
            if pid not in sepsis_ids:
                continue
            age_s = r["age"].strip()
            if age_s == "> 89":
                age = 90
            else:
                try:
                    age = int(age_s)
                except ValueError:
                    continue
            if age < 18:
                continue
            los_min = float(r["unitdischargeoffset"]) if r["unitdischargeoffset"] else 0.0
            if los_min < 360:  # >= 6h
                continue
            stays[pid] = {
                "hosp_id": r["hospitalid"],
                "hosp_mort": r["hospitaldischargestatus"] == "Expired",
                "weight": float(r["admissionweight"]) if r["admissionweight"] else None,
            }
            hosp_counts[r["hospitalid"]] += 1

    print(f"Adult Sepsis ICU stays (LOS>=6h): {len(stays):,} across {len(hosp_counts)} hospitals")

    # 2b. Check infusionDrug for vasopressors in 0-24h (offset in minutes)
    vaso_kws = ("norepinephrine", "levophed", "epinephrine", "vasopressin", "phenylephrine", "neosynephrine", "dopamine")
    first_vaso_min = {}
    with gzip.open(os.path.join(root, "infusionDrug.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = r["patientunitstayid"]
            if pid not in stays:
                continue
            dname = r["drugname"].lower()
            if any(k in dname for k in vaso_kws):
                try:
                    off = float(r["infusionoffset"])
                except ValueError:
                    continue
                if -120 <= off <= 1440:
                    if pid not in first_vaso_min or off < first_vaso_min[pid]:
                        first_vaso_min[pid] = off

    # 2c. Check intakeOutput for 0-6h & 0-24h intake
    intake_6h = defaultdict(float)
    intake_24h = defaultdict(float)
    has_io = set()
    hosp_with_io = set()
    with gzip.open(os.path.join(root, "intakeOutput.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = r["patientunitstayid"]
            if pid not in stays:
                continue
            try:
                off = float(r["intakeoutputoffset"])
                val = float(r["intaketotal"])
            except ValueError:
                continue
            has_io.add(pid)
            hosp_with_io.add(stays[pid]["hosp_id"])
            if 0 <= off <= 360 and val > 0:
                intake_6h[pid] += val
            if 0 <= off <= 1440 and val > 0:
                intake_24h[pid] += val

    io_stays = [p for p in stays if p in has_io]
    strat_a = [p for p in io_stays if p in first_vaso_min and first_vaso_min[p] <= 120 and intake_6h[p] <= 1000]
    strat_b = [p for p in io_stays if intake_6h[p] > 1500 and (p not in first_vaso_min or first_vaso_min[p] > 120)]
    strat_b_shock = [p for p in strat_b if p in first_vaso_min]

    print(f"Stays with intakeOutput recorded: {len(io_stays):,} ({pct(len(io_stays), len(stays))}%) across {len(hosp_with_io)} hospitals")
    print(f"Any vasopressor within 24h: {len(first_vaso_min):,} ({pct(len(first_vaso_min), len(stays))}%)")
    print(f"Strategy A (Early Vaso <=2h & 6h intake <=1000mL): n={len(strat_a):,}, hosp mort: {pct(sum(stays[p]['hosp_mort'] for p in strat_a), len(strat_a))}%")
    print(f"  6h intake mL med(IQR): {med_iqr([intake_6h[p] for p in strat_a])}, 24h: {med_iqr([intake_24h[p] for p in strat_a])}")
    print(f"Strategy B (6h intake >1500mL & no vaso <=2h): n={len(strat_b):,} (w/ vaso 24h: {len(strat_b_shock):,})")
    print(f"  6h intake mL med(IQR): {med_iqr([intake_6h[p] for p in strat_b])}, 24h: {med_iqr([intake_24h[p] for p in strat_b])}")
    print(f"  Hosp mort (all B): {pct(sum(stays[p]['hosp_mort'] for p in strat_b), len(strat_b))}% | (B w/ vaso): {pct(sum(stays[p]['hosp_mort'] for p in strat_b_shock), len(strat_b_shock))}%")
    print(f"eICU audit completed in {time.time()-t0:.1f}s")

    return {
        "database": "eICU-CRD 2.0",
        "sepsis_icu_stays": len(stays),
        "io_recorded": len(io_stays),
        "hospitals_with_io": len(hosp_with_io),
        "vaso_24h": len(first_vaso_min),
        "strat_a_n": len(strat_a),
        "strat_b_n": len(strat_b),
        "strat_b_shock_n": len(strat_b_shock),
    }


# ==============================================================================
# 3. SICdb 1.0.8 AUDIT
# ==============================================================================
def audit_sicdb():
    t0 = time.time()
    print("\n" + "=" * 70)
    print("3. AUDITING SICdb 1.0.8 (Austria)")
    print("=" * 70)
    root = str(SICDB_DIR)

    # 3a. Find exact drug/fluid/lab IDs
    vaso_ids = {}
    fluid_ids = {}
    lac_ids = {}
    with gzip.open(os.path.join(root, "d_references.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            gid = r["ReferenceGlobalID"]
            val = r["ReferenceValue"]
            rname = r["ReferenceName"]
            low = val.lower()
            if rname == "Drug" and any(k in low for k in ("noradren", "norepi", "arterenol", "vasopressin", "adrenalin", "suprarenin")):
                vaso_ids[gid] = val
            if rname == "Fluid" and any(k in low for k in ("elomel", "ringer", "nacl", "albumin", "gelofusin", "volulyte", "kristall", "sterofundin")):
                fluid_ids[gid] = val
            if rname == "Laboratory" and any(k in low for k in ("laktat", "lactat")):
                lac_ids[gid] = val

    print(f"SICdb mapped IDs -> Vasopressors: {len(vaso_ids)}, Fluids: {len(fluid_ids)}, Lactate: {len(lac_ids)}")
    print("  Vaso sample:", list(vaso_ids.items())[:8])
    print("  Lac sample:", list(lac_ids.items())[:6])

    # 3b. Load cases
    cases = {}
    with gzip.open(os.path.join(root, "cases.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            cid = r["CaseID"]
            los_s = float(r["TimeOfStay"]) if r["TimeOfStay"] else 0.0
            if los_s < 21600:  # >= 6h
                continue
            dead_28d = False
            if r["OffsetOfDeath"]:
                try:
                    if float(r["OffsetOfDeath"]) <= 28 * 86400:
                        dead_28d = True
                except ValueError:
                    pass
            cases[cid] = {"dead_28d": dead_28d, "los_h": los_s / 3600.0}

    # 3c. Scan laboratory for lactate > 2.0 in first 24h (offset in seconds)
    lac_cases = set()
    lac_gt2_cases = set()
    with gzip.open(os.path.join(root, "laboratory.csv.gz"), "rt", errors="ignore") as f:
        r = csv.DictReader(f)
        for row in r:
            cid = row["CaseID"]
            if cid not in cases:
                continue
            if row["LaboratoryID"] in lac_ids:
                try:
                    off = float(row["Offset"])
                    val = float(row["LaboratoryValue"])
                except ValueError:
                    continue
                if -21600 <= off <= 86400:
                    lac_cases.add(cid)
                    if val > 2.0:
                        lac_gt2_cases.add(cid)

    # 3d. Scan medication for vasopressors & fluids in first 24h
    first_vaso_h = {}
    fluid_6h_cases = set()
    with gzip.open(os.path.join(root, "medication.csv.gz"), "rt", errors="ignore") as f:
        r = csv.DictReader(f)
        print("  SICdb medication cols:", r.fieldnames)
        for row in r:
            cid = row["CaseID"]
            if cid not in cases:
                continue
            did = row["DrugID"]
            try:
                off_h = float(row["Offset"]) / 3600.0
            except ValueError:
                continue
            if did in vaso_ids and -2.0 <= off_h <= 24.0:
                if cid not in first_vaso_h or off_h < first_vaso_h[cid]:
                    first_vaso_h[cid] = off_h
            if did in fluid_ids and 0.0 <= off_h <= 6.0:
                fluid_6h_cases.add(cid)

    shock_proxy = [c for c in lac_gt2_cases if c in first_vaso_h]
    print(f"SICdb adult/all cases (LOS>=6h): {len(cases):,}")
    print(f"  Lactate recorded ([-6h,24h]): {len(lac_cases):,} ({pct(len(lac_cases), len(cases))}%) | Lactate >2: {len(lac_gt2_cases):,}")
    print(f"  Vasopressor within 24h: {len(first_vaso_h):,} ({pct(len(first_vaso_h), len(cases))}%)")
    print(f"  Shock proxy (Lactate >2 + Vaso 24h): {len(shock_proxy):,} | 28d mort: {pct(sum(cases[c]['dead_28d'] for c in shock_proxy), len(shock_proxy))}%")
    print(f"  Fluids recorded in medication table (0-6h): {len(fluid_6h_cases):,}")
    print(f"SICdb audit completed in {time.time()-t0:.1f}s")

    return {
        "database": "SICdb 1.0.8",
        "total_cases_6h": len(cases),
        "lactate_gt2": len(lac_gt2_cases),
        "vaso_24h": len(first_vaso_h),
        "shock_proxy_n": len(shock_proxy),
    }


# ==============================================================================
# 4. HiRID 1.1.1 AUDIT (10% Stratified Partition Sample: 25/250 CSVs)
# ==============================================================================
def audit_hirid():
    t0 = time.time()
    print("\n" + "=" * 70)
    print("4. AUDITING HiRID 1.1.1 (Switzerland - 10% Partition Sample: 25/250)")
    print("=" * 70)
    root = str(HIRID_DIR)
    csv_dir = os.path.join(root, "merged_stage/merged_stage/csv")
    parts = sorted([f for f in os.listdir(csv_dir) if f.startswith("part-") and f.endswith(".csv")])
    sample_parts = parts[:25]

    # Inspect header of part-0.csv
    with open(os.path.join(csv_dir, sample_parts[0]), "r") as f:
        hdr = next(csv.reader(f))
    print(f"HiRID merged_stage columns ({len(hdr)}): {hdr[:12]} ...")

    # Check relevant merged variable names (vm1=HR, vm5=MAP, vm136=Lactate, pm39=Norepi, vm31=Fluid balance/intake etc.)
    key_cols = [c for c in hdr if any(k in c.lower() for k in ("patientid", "datetime", "vm5", "vm136", "pm39", "pm40", "pm41", "vm24", "vm31", "vm32"))]
    print("  Matched merged cols:", key_cols[:15])

    pids = set()
    has_map = set()
    has_lac = set()
    has_norepi = set()
    for pf in sample_parts:
        with open(os.path.join(csv_dir, pf), "r") as f:
            r = csv.DictReader(f)
            for row in r:
                pid = row.get("patientid")
                if not pid:
                    continue
                pids.add(pid)
                if row.get("vm5"):
                    has_map.add(pid)
                if row.get("vm136"):
                    has_lac.add(pid)
                if row.get("pm39") and row.get("pm39") not in ("0", "0.0", ""):
                    has_norepi.add(pid)

    scale = len(parts) / len(sample_parts)
    print(f"Sampled {len(pids):,} patients (~{int(len(pids)*scale):,} full dataset):")
    print(f"  MAP (vm5) cov: {pct(len(has_map), len(pids))}% | Lactate (vm136) cov: {pct(len(has_lac), len(pids))}% | Norepi (pm39) use: {pct(len(has_norepi), len(pids))}% (~{int(len(has_norepi)*scale):,} full)")
    print(f"HiRID audit completed in {time.time()-t0:.1f}s")

    return {
        "database": "HiRID 1.1.1",
        "sampled_patients": len(pids),
        "est_full_patients": int(len(pids) * scale),
        "est_norepi_patients": int(len(has_norepi) * scale),
        "lactate_cov_pct": pct(len(has_lac), len(pids)),
    }


# ==============================================================================
# 5. NWICU 0.1.0 AUDIT (Contemporary Medication Execution Sensitivity Cohort)
# ==============================================================================
def audit_nwicu():
    t0 = time.time()
    print("\n" + "=" * 70)
    print("5. AUDITING NWICU 0.1.0 (Northwestern Contemporary Cohort)")
    print("=" * 70)
    root = str(NWICU_DIR)

    sepsis_hadms = set()
    with gzip.open(os.path.join(root, "nw_hosp/diagnoses_icd.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            code = r["icd_code"].strip().upper()
            if code.startswith(("A40", "A41", "R652")) or code in ("99591", "99592", "78552"):
                sepsis_hadms.add(r["hadm_id"])

    icu_hadms = set()
    with gzip.open(os.path.join(root, "nw_icu/icustays.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            if r["hadm_id"] in sepsis_hadms:
                icu_hadms.add(r["hadm_id"])

    vaso_hadms = set()
    bal_hadms = set()
    ns_hadms = set()
    alb_hadms = set()
    with gzip.open(os.path.join(root, "nw_hosp/emar.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            hid = r["hadm_id"]
            if hid not in icu_hadms:
                continue
            med = r["medication"].lower()
            if any(k in med for k in ("norepinephrine", "vasopressin", "epinephrine", "phenylephrine")):
                vaso_hadms.add(hid)
            if any(k in med for k in ("lactated ringer", "plasma-lyte", "plasmalyte")):
                bal_hadms.add(hid)
            if "sodium chloride 0.9%" in med or "normal saline" in med:
                ns_hadms.add(hid)
            if "albumin" in med:
                alb_hadms.add(hid)

    print(f"NWICU Sepsis ICU hospitalizations: {len(icu_hadms):,}")
    print(f"  EMAR Vasopressor: {len(vaso_hadms):,} ({pct(len(vaso_hadms), len(icu_hadms))}%)")
    print(f"  EMAR Balanced Crystalloid: {len(bal_hadms):,} ({pct(len(bal_hadms), len(icu_hadms))}%)")
    print(f"  EMAR 0.9% NaCl: {len(ns_hadms):,} ({pct(len(ns_hadms), len(icu_hadms))}%)")
    print(f"  EMAR Albumin: {len(alb_hadms):,} ({pct(len(alb_hadms), len(icu_hadms))}%)")
    print(f"NWICU audit completed in {time.time()-t0:.1f}s")

    return {
        "database": "NWICU 0.1.0",
        "sepsis_icu_hadms": len(icu_hadms),
        "vaso_n": len(vaso_hadms),
        "balanced_cryst_n": len(bal_hadms),
        "ns_n": len(ns_hadms),
        "albumin_n": len(alb_hadms),
    }


if __name__ == "__main__":
    summary = {}
    summary["mimic"] = audit_mimic()
    summary["eicu"] = audit_eicu()
    summary["sicdb"] = audit_sicdb()
    summary["hirid"] = audit_hirid()
    summary["nwicu"] = audit_nwicu()

    out_json = str(RESULTS_DIR / "step0_feasibility_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print("\nSaved audit summary to:", out_json)
