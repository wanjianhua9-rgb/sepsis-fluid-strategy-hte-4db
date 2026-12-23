#!/usr/bin/env python3
"""
_paths.py — Single source of truth for every directory used by the Direction 1
(sepsis early-vasopressor + restrictive-fluid HTE) cohort-extraction pipeline.

No absolute path from the original analysis workstation is required. Each
directory is resolved as:

  1. the environment variable in the second column, if set;
  2. otherwise a default path relative to the repository root.

Environment variable   Default                 Contents
---------------------  ----------------------  ------------------------------------------
MIMIC_IV_DIR           data/mimiciv-3.1        MIMIC-IV v3.1 (hosp/, icu/)
EICU_CRD_DIR           data/eicu-crd-2.0       eICU-CRD v2.0 (*.csv.gz tables)
SICDB_DIR              data/sicdb-1.0.8        SICdb v1.0.8 tables
HIRID_DIR              data/hirid-1.1.1        HiRID v1.1.1 (reference/, raw_stage/)
NWICU_DIR              data/nwicu-0.1.0        NWICU v0.1.0 tables
DERIVED_DIR            derived                 Patient-level analytic wide tables (git-ignored)
RESULTS_DIR            results                 Aggregate audit tables and summaries
FIGURE_DIR             figures                 Publication figures

See config/paths.example.env for a copy-paste template.
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def _dir(env_var, default):
    """Resolve a directory from an environment variable or a repo-relative default."""
    raw = os.environ.get(env_var)
    path = Path(raw).expanduser() if raw else REPO_ROOT / default
    if not path.is_absolute():
        path = REPO_ROOT / path
    return path.resolve()


# Credentialed PhysioNet databases (never committed)
MIMIC_IV_DIR = _dir("MIMIC_IV_DIR", "data/mimiciv-3.1")
EICU_CRD_DIR = _dir("EICU_CRD_DIR", "data/eicu-crd-2.0")
SICDB_DIR = _dir("SICDB_DIR", "data/sicdb-1.0.8")
HIRID_DIR = _dir("HIRID_DIR", "data/hirid-1.1.1")
NWICU_DIR = _dir("NWICU_DIR", "data/nwicu-0.1.0")

# Outputs: patient-level analytic tables stay out of version control
DERIVED_DIR = _dir("DERIVED_DIR", "derived")
RESULTS_DIR = _dir("RESULTS_DIR", "results")
FIGURE_DIR = _dir("FIGURE_DIR", "figures")

for _out in (DERIVED_DIR, RESULTS_DIR, FIGURE_DIR):
    _out.mkdir(parents=True, exist_ok=True)
