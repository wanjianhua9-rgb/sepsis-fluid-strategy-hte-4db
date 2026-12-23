#!/usr/bin/env python3
"""
Fast Part 2 Feasibility Audit:
- MIMIC-IV 3.1 baseline lab coverage via C-speed awk
- eICU-CRD 2.0, SICdb 1.0.8, HiRID 1.1.1, NWICU 0.1.0 full feasibility metrics
"""

import os
import gzip
import csv
import json
import time
import subprocess
from collections import defaultdict
from datetime import datetime
import numpy as np
from _paths import EICU_CRD_DIR, SICDB_DIR, HIRID_DIR, NWICU_DIR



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


def audit_eicu():
    t0 = time.time()
    print("\n=== 2. eICU-CRD 2.0 ===", flush=True)
    root = str(EICU_CRD_DIR)
    sepsis_ids = set()
    with gzip.open(os.path.join(root, "diagnosis.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            ds = r["diagnosisstring"].lower()
            if "sepsis" in ds or "septic" in ds:
                sepsis_ids.add(r["patientunitstayid"])

    stays = {}
    hosp_counts = defaultdict(int)
    with gzip.open(os.path.join(root, "patient.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = r["patientunitstayid"]
            if pid not in sepsis_ids:
                continue
            age_s = r["age"].strip()
            age = 90 if age_s == "> 89" else (int(age_s) if age_s.isdigit() else 0)
            if age < 18:
                continue
            los_min = float(r["unitdischargeoffset"]) if r["unitdischargeoffset"] else 0.0
            if los_min < 360:
                continue
            stays[pid] = {
                "hosp_id": r["hospitalid"],
                "hosp_mort": r["hospitaldischargestatus"] == "Expired",
            }
            hosp_counts[r["hospitalid"]] += 1

    vaso_kws = ("norepinephrine", "levophed", "epinephrine", "vasopressin", "phenylephrine", "neosynephrine", "dopamine")
    first_vaso_min = {}
    with gzip.open(os.path.join(root, "infusionDrug.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            pid = r["patientunitstayid"]
            if pid not in stays:
                continue
            if any(k in r["drugname"].lower() for k in vaso_kws):
                try:
                    off = float(r["infusionoffset"])
                except ValueError:
                    continue
                if -120 <= off <= 1440:
                    if pid not in first_vaso_min or off < first_vaso_min[pid]:
                        first_vaso_min[pid] = off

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

    print(f"Adult Sepsis ICU stays (LOS>=6h): {len(stays):,} ({len(hosp_counts)} hospitals)", flush=True)
    print(f"Stays w/ intakeOutput: {len(io_stays):,} ({pct(len(io_stays), len(stays))}%, {len(hosp_with_io)} hospitals)", flush=True)
    print(f"Any vasopressor <=24h: {len(first_vaso_min):,} ({pct(len(first_vaso_min), len(stays))}%)", flush=True)
    print(f"Strategy A (Vaso<=2h & 6h<=1000mL): n={len(strat_a):,} | 6h med(IQR): {med_iqr([intake_6h[p] for p in strat_a])} | 24h: {med_iqr([intake_24h[p] for p in strat_a])} | Hosp mort: {pct(sum(stays[p]['hosp_mort'] for p in strat_a), len(strat_a))}%", flush=True)
    print(f"Strategy B (6h>1500mL & no vaso<=2h): n={len(strat_b):,} (w/ vaso 24h: {len(strat_b_shock):,}) | 6h med(IQR): {med_iqr([intake_6h[p] for p in strat_b])} | 24h: {med_iqr([intake_24h[p] for p in strat_b])} | Hosp mort all: {pct(sum(stays[p]['hosp_mort'] for p in strat_b), len(strat_b))}% / shock: {pct(sum(stays[p]['hosp_mort'] for p in strat_b_shock), len(strat_b_shock))}%", flush=True)
    print(f"Done in {time.time()-t0:.1f}s", flush=True)


def audit_sicdb():
    t0 = time.time()
    print("\n=== 3. SICdb 1.0.8 (Austria) ===", flush=True)
    root = str(SICDB_DIR)
    vaso_ids, fluid_ids, lac_ids = {}, {}, {}
    with gzip.open(os.path.join(root, "d_references.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            gid, val, rname = r["ReferenceGlobalID"], r["ReferenceValue"], r["ReferenceName"]
            low = val.lower()
            if rname == "Drug" and any(k in low for k in ("noradren", "norepi", "arterenol", "vasopressin", "adrenalin", "suprarenin")):
                vaso_ids[gid] = val
            if rname == "Fluid" and any(k in low for k in ("elomel", "ringer", "nacl", "albumin", "gelofusin", "volulyte", "kristall", "sterofundin")):
                fluid_ids[gid] = val
            if rname == "Laboratory" and any(k in low for k in ("laktat", "lactat")):
                lac_ids[gid] = val

    print(f"Mapped IDs -> Vaso: {len(vaso_ids)}, Fluid: {len(fluid_ids)}, Lactate: {len(lac_ids)}", flush=True)
    print("  Vaso:", list(vaso_ids.items())[:8], flush=True)
    print("  Lactate:", list(lac_ids.items())[:6], flush=True)

    cases = {}
    with gzip.open(os.path.join(root, "cases.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            los_s = float(r["TimeOfStay"]) if r["TimeOfStay"] else 0.0
            if los_s < 21600:
                continue
            dead_28d = False
            if r["OffsetOfDeath"]:
                try:
                    if float(r["OffsetOfDeath"]) <= 28 * 86400:
                        dead_28d = True
                except ValueError:
                    pass
            cases[r["CaseID"]] = {"dead_28d": dead_28d}

    lac_cases, lac_gt2 = set(), set()
    with gzip.open(os.path.join(root, "laboratory.csv.gz"), "rt", errors="ignore") as f:
        for row in csv.DictReader(f):
            cid = row["CaseID"]
            if cid not in cases or row["LaboratoryID"] not in lac_ids:
                continue
            try:
                off = float(row["Offset"])
                val = float(row["LaboratoryValue"])
            except ValueError:
                continue
            if -21600 <= off <= 86400:
                lac_cases.add(cid)
                if val > 2.0:
                    lac_gt2.add(cid)

    first_vaso_h = {}
    fluid_6h = defaultdict(float)
    with gzip.open(os.path.join(root, "medication.csv.gz"), "rt", errors="ignore") as f:
        r = csv.DictReader(f)
        print("  medication cols:", r.fieldnames, flush=True)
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
                try:
                    fluid_6h[cid] += float(row.get("Amount") or 0.0)
                except ValueError:
                    pass

    shock_proxy = [c for c in lac_gt2 if c in first_vaso_h]
    print(f"Cases (LOS>=6h): {len(cases):,} | Lac recorded: {len(lac_cases):,} ({pct(len(lac_cases), len(cases))}%) | Lac>2: {len(lac_gt2):,}", flush=True)
    print(f"Vaso <=24h: {len(first_vaso_h):,} ({pct(len(first_vaso_h), len(cases))}%) | Shock proxy (Lac>2 & Vaso): {len(shock_proxy):,} | 28d mort: {pct(sum(cases[c]['dead_28d'] for c in shock_proxy), len(shock_proxy))}%", flush=True)
    print(f"Done in {time.time()-t0:.1f}s", flush=True)


def audit_hirid():
    t0 = time.time()
    print("\n=== 4. HiRID 1.1.1 (Switzerland - 10% Sample: 25/250 CSVs) ===", flush=True)
    root = str(HIRID_DIR)
    csv_dir = os.path.join(root, "merged_stage/merged_stage/csv")
    parts = sorted([f for f in os.listdir(csv_dir) if f.startswith("part-") and f.endswith(".csv")])
    sample_parts = parts[:25]

    with open(os.path.join(csv_dir, sample_parts[0]), "r") as f:
        hdr = next(csv.reader(f))
    print(f"merged_stage cols ({len(hdr)}): sample {hdr[:10]}", flush=True)

    pids, has_map, has_lac, lac_gt2, has_norepi = set(), set(), set(), set(), set()
    for pf in sample_parts:
        with open(os.path.join(csv_dir, pf), "r") as f:
            for row in csv.DictReader(f):
                pid = row.get("patientid")
                if not pid:
                    continue
                pids.add(pid)
                if row.get("vm5"):
                    has_map.add(pid)
                lv = row.get("vm136")
                if lv:
                    has_lac.add(pid)
                    try:
                        if float(lv) > 2.0:
                            lac_gt2.add(pid)
                    except ValueError:
                        pass
                nv = row.get("pm39")
                if nv and nv not in ("0", "0.0", ""):
                    has_norepi.add(pid)

    scale = len(parts) / len(sample_parts)
    shock = lac_gt2 & has_norepi
    print(f"Sampled {len(pids):,} pts (~{int(len(pids)*scale):,} full):", flush=True)
    print(f"  MAP (vm5): {pct(len(has_map), len(pids))}% | Lactate (vm136): {pct(len(has_lac), len(pids))}% | Lac>2: {len(lac_gt2):,} (~{int(len(lac_gt2)*scale):,} full)", flush=True)
    print(f"  Norepi (pm39): {len(has_norepi):,} (~{int(len(has_norepi)*scale):,} full) | Shock proxy (Lac>2 & Norepi): {len(shock):,} (~{int(len(shock)*scale):,} full)", flush=True)
    print(f"Done in {time.time()-t0:.1f}s", flush=True)


def audit_nwicu():
    t0 = time.time()
    print("\n=== 5. NWICU 0.1.0 (Contemporary EMAR Sensitivity Cohort) ===", flush=True)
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

    vaso_h, bal_h, ns_h, alb_h = set(), set(), set(), set()
    with gzip.open(os.path.join(root, "nw_hosp/emar.csv.gz"), "rt", errors="ignore") as f:
        for r in csv.DictReader(f):
            hid = r["hadm_id"]
            if hid not in icu_hadms:
                continue
            med = r["medication"].lower()
            if any(k in med for k in ("norepinephrine", "vasopressin", "epinephrine", "phenylephrine")):
                vaso_h.add(hid)
            if any(k in med for k in ("lactated ringer", "plasma-lyte", "plasmalyte")):
                bal_h.add(hid)
            if "sodium chloride 0.9%" in med or "normal saline" in med:
                ns_h.add(hid)
            if "albumin" in med:
                alb_h.add(hid)

    print(f"NWICU Sepsis ICU hospitalizations: {len(icu_hadms):,}", flush=True)
    print(f"  Vasopressor: {len(vaso_h):,} ({pct(len(vaso_h), len(icu_hadms))}%) | Balanced Cryst: {len(bal_h):,} ({pct(len(bal_h), len(icu_hadms))}%) | 0.9% NaCl: {len(ns_h):,} ({pct(len(ns_h), len(icu_hadms))}%) | Albumin: {len(alb_h):,} ({pct(len(alb_h), len(icu_hadms))}%)", flush=True)
    print(f"Done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    audit_eicu()
    audit_sicdb()
    audit_hirid()
    audit_nwicu()
