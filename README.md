# Early Vasopressor + Restrictive Fluid in Septic Shock: Four-Database Target Trial Emulation and Treatment-Effect Heterogeneity

> **Code and aggregate-result repository** for the manuscript
> **"Vascular Tone and Perfusion Phenotypes Govern Optimal Early Vasopressor Versus Fluid Resuscitation Strategy in Septic Shock: A Four-Database Cross-Continental Target Trial Emulation and Heterogeneous Treatment Effect Analysis"**
> *(STROBE and Hernán–Robins target trial emulation framework · N = 5,278 across 4 databases and 2 continents · MIT License)*
> *(中文说明见 [README_zh.md](README_zh.md))*

## ⚠️ Scope of this snapshot

This repository ships the **cohort-extraction and feasibility-audit code** (Step 0, 1, 3a, 4a)
that builds the analytic wide tables for all four databases, plus the **published aggregate
result tables and figures**. The statistical modelling layer — cross-fitted AIPW with overlap
weighting, BLP/AUTOC calibration, DR-/R-Learner CATE transfer, IVW meta-analysis, and the
figure/manuscript builders — **is not part of this snapshot**. See
[docs/ANALYSIS_PIPELINE.md](docs/ANALYSIS_PIPELINE.md) for the exact boundary.

## Study in brief

Neutral average effects in CLOVERS and ARISE FLUIDS raise the question of whether bedside
physiology identifies who benefits from early vasopressor plus restrictive fluid versus
delayed vasopressor plus liberal fluid. We emulated that trial in four ICU databases and
tested whether a small set of vascular-tone and perfusion markers reproduces the same effect
modification on both continents.

| Database (country) | Role | Analytic N | Arm 1 / Arm 0 |
| :--- | :--- | :---: | :---: |
| MIMIC-IV v3.1 (USA, single centre) | Derivation | 2,078 | 1,433 / 645 |
| eICU-CRD v2.0 (USA, 52 hospitals) | External validation | 1,757 | 1,172 / 585 |
| HiRID v1.1.1 (Switzerland, Bern) | External validation | 1,115 | 697 / 418 |
| SICdb v1.0.8 (Austria, Salzburg) | External validation, EU-adapted fluid threshold | 328 | 220 / 108 |
| **Total** | **4 databases, 2 continents** | **5,278** | **3,522 / 1,756** |

Exposure contrast (`tte_arm`): **Arm 1** = vasopressor started ≤ 2 h **and** 0–6 h resuscitation
fluid ≤ 1,000 mL; **Arm 0** = vasopressor started > 2 h **and** 0–6 h fluid > 1,500 mL.

Key published results, as recorded in the aggregate tables shipped here: the average effect is
neutral (pooled RD +0.65%, 95% CI −2.27% to +3.57%, P = 0.665), while a five-feature bedside
model (`lactate`, `sbp`, `map`, `age`, `creatinine`) transports zero-shot to the three external
databases (BLP slope +0.941, 95% CI +0.178 to +1.704, P = 0.0156, I² = 0.0%) and five vascular
tone / perfusion markers show directionally concordant modification with I² = 0.0%.

## Repository structure

```text
github_repo_direction1_sepsis_fluid_hte/
├── README.md                                    # This file
├── README_zh.md                                 # Chinese documentation
├── LICENSE                                      # MIT
├── CITATION.cff                                 # Machine-readable citation
├── requirements.txt                             # numpy + pandas only
├── .gitignore                                   # Excludes raw data, derived patient-level tables
├── run_extraction.sh                            # Stage launcher (audit | extract | all)
├── config/
│   └── paths.example.env                        # Environment-variable template for local paths
├── docs/
│   ├── DATA_DICTIONARY.md                       # Cohort, exposure, columns, unit harmonisation
│   └── ANALYSIS_PIPELINE.md                     # Implemented vs. missing pipeline components
├── scripts/
│   ├── _paths.py                                # Central path resolver (env vars, repo-relative defaults)
│   ├── audit_step0_feasibility.py               # Step 0: cross-database feasibility audit
│   ├── audit_step0_part2.py                     # Step 0b: fast coverage audit (eICU/SICdb/HiRID/NWICU)
│   ├── step1_extract_mimic_tte.py               # Step 1: MIMIC-IV v3.1 TTE cohort + Table 1
│   ├── step3a_extract_eicu_sicdb_tte.py         # Step 3a: eICU-CRD v2.0 + SICdb v1.0.8 cohorts
│   └── step4a_extract_hirid_raw_tte.py          # Step 4a: HiRID v1.1.1 raw_stage cohort
├── results/                                     # Aggregate tables only (no patient-level data)
│   ├── Table1_FourDB_Baseline_Characteristics.csv
│   ├── mimic_table1_baseline.csv
│   ├── Step3_External_Validation_Summary.csv
│   ├── Step3_Effect_Modifier_MetaAnalysis.csv
│   ├── Step4_FourDB_Validation_Summary.csv
│   ├── Step4_FourDB_Effect_Modifier_MetaAnalysis.csv
│   ├── TableS4_Direction1_Bulletproof_Upgrades.csv
│   └── TableS5_Direction1_Endpoint_and_Policy_Details.csv
└── figures/                                     # 300 dpi PNG main / supplementary figures + graphical abstract
```

## Quick start

```bash
pip install -r requirements.txt

cp config/paths.example.env config/paths.env
# edit the five database paths
set -a; source config/paths.env; set +a

bash run_extraction.sh            # audit + all four cohorts
bash run_extraction.sh audit      # feasibility audit only
bash run_extraction.sh extract    # cohort extraction only
```

Every path is resolved by `scripts/_paths.py` from an environment variable, falling back to a
repository-relative default, so no source file needs editing:

| Variable | Default | Used by | Contents |
| :--- | :--- | :--- | :--- |
| `MIMIC_IV_DIR` | `data/mimiciv-3.1` | audit, step1 | MIMIC-IV v3.1 `hosp/` + `icu/` |
| `EICU_CRD_DIR` | `data/eicu-crd-2.0` | audit, step3a | eICU-CRD v2.0 tables |
| `SICDB_DIR` | `data/sicdb-1.0.8` | audit, step3a | SICdb v1.0.8 tables |
| `HIRID_DIR` | `data/hirid-1.1.1` | audit, step4a | HiRID v1.1.1 `reference/` + `raw_stage/` |
| `NWICU_DIR` | `data/nwicu-0.1.0` | audit | NWICU v0.1.0 (feasibility audit only) |
| `DERIVED_DIR` | `derived` | step1, step3a, step4a | Patient-level analytic tables (**git-ignored**) |
| `RESULTS_DIR` | `results` | audit, step1 | Aggregate audit tables and summaries |
| `FIGURE_DIR` | `figures` | — | Figures |

`derived/` receives one wide table per database (70 / 48 / 43 / 37 columns) containing
identifiers (`stay_id`, `subject_id`, `hadm_id`, `hospital_id`); it is git-ignored by design.

## Results files

| File | Content |
| :--- | :--- |
| `Table1_FourDB_Baseline_Characteristics.csv` | Baseline characteristics by arm across the four databases |
| `mimic_table1_baseline.csv` | MIMIC-IV Table 1 with missingness and standardised mean differences |
| `Step3_External_Validation_Summary.csv` | Per-cohort AIPW risk difference, max SMD before/after overlap weighting, BLP slope, AUTOC, Q1-vs-rest contrast |
| `Step3_Effect_Modifier_MetaAnalysis.csv` | Three-database effect-modifier estimates (β per SD, pooled IVW) |
| `Step4_FourDB_Validation_Summary.csv` | Four-database validation summary (same estimands as above) |
| `Step4_FourDB_Effect_Modifier_MetaAnalysis.csv` | Four-database effect-modifier meta-analysis with I² |
| `TableS4_Direction1_Bulletproof_Upgrades.csv` | Sensitivity upgrades: pooled BLP, ARR and NNT contrasts |
| `TableS5_Direction1_Endpoint_and_Policy_Details.csv` | Per-endpoint ATE, BLP and ARR/NNT by database |

## Data availability and compliance

No patient-level data are distributed. MIMIC-IV v3.1, eICU-CRD v2.0, SICdb v1.0.8, HiRID v1.1.1
and NWICU v0.1.0 require credentialed PhysioNet access and completion of the required training;
the extraction scripts read those copies read-only. All shipped tables are aggregate estimates.

## License

MIT — see [LICENSE](LICENSE).
