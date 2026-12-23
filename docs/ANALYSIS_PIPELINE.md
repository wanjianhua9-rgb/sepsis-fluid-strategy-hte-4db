# Analysis Pipeline — what is implemented here and what is not

Direction 1 is reported as a five-step pipeline (Step 0 → Step 4). **Three of the steps are
shipped as runnable code in this repository; the modelling steps are not.** This page states
the boundary explicitly so that reviewers, readers and future maintainers are not misled.

## 1. Implemented in this repository

| Step | Script | Input | Output |
| :--- | :--- | :--- | :--- |
| Step 0 — feasibility audit | `scripts/audit_step0_feasibility.py` | raw MIMIC-IV, eICU-CRD, SICdb, HiRID, NWICU | `results/step0_feasibility_summary.json` |
| Step 0 (part 2) — fast coverage audit | `scripts/audit_step0_part2.py` | eICU-CRD, SICdb, HiRID, NWICU | console report (MIMIC lab coverage via `awk`) |
| Step 1 — MIMIC-IV derivation cohort | `scripts/step1_extract_mimic_tte.py` | MIMIC-IV v3.1 `hosp/`, `icu/` | `derived/mimic_direction1_tte.csv` (70 columns), `results/mimic_table1_baseline.csv` |
| Step 3a — external validation cohorts | `scripts/step3a_extract_eicu_sicdb_tte.py` | eICU-CRD v2.0, SICdb v1.0.8 | `derived/eicu_direction1_tte.csv`, `derived/sicdb_direction1_tte.csv` |
| Step 4a — Swiss cohort | `scripts/step4a_extract_hirid_raw_tte.py` | HiRID v1.1.1 `reference/`, `raw_stage/` | `derived/hirid_direction1_tte.csv` |

All five scripts are read-only with respect to the source databases, use the shared path
resolver `scripts/_paths.py`, and require only `numpy` and `pandas`.

## 2. NOT included in this snapshot

The following components produced the submitted estimates, but their source files are not
present in this repository snapshot. The **aggregate outputs** they generated are shipped in
`results/` and `figures/`:

| Missing component | What it did | Published outputs it produced |
| :--- | :--- | :--- |
| Step 2 — cross-fitted AIPW / overlap weighting | 5-fold cross-fitted augmented IPW ATE, overlap weights, post-weighting SMD, BLP and AUTOC/RATE calibration | `Step3_External_Validation_Summary.csv`, `Step4_FourDB_Validation_Summary.csv` |
| Step 3 — CATE / effect-modifier analysis | DR-Learner and R-Learner ridge ensembles trained in MIMIC-IV, zero-shot transfer to eICU-CRD / HiRID / SICdb, IVW fixed-effect pooling | `Step3_Effect_Modifier_MetaAnalysis.csv`, `Step4_FourDB_Effect_Modifier_MetaAnalysis.csv` |
| Step 4 — sensitivity and endpoint analyses | LOFO ablations, alternative endpoints, NNT/ARR policy contrasts, E-value style upgrades | `TableS4_Direction1_Bulletproof_Upgrades.csv`, `TableS5_Direction1_Endpoint_and_Policy_Details.csv` |
| Figure builders | 300 dpi main and supplementary figures, graphical abstract | `figures/Figure1`–`Figure4`, `figures/FigureS1`–`FigureS4`, `figures/Graphical_Abstract_920x300.png` |
| Manuscript builders | DOCX manuscript, cover letter, supplementary material | not distributed (editorial documents) |

Consequently, `bash run_extraction.sh` reproduces the **analytic cohorts** (and therefore the
sample sizes, baseline Table 1 and every input the models consume), but it does not
re-estimate the treatment effects. Anyone regenerating the effect estimates must re-implement
Step 2–4 from the protocol description in the manuscript; the shipped aggregate tables serve
as the numerical reference to validate such a re-implementation.

## 3. Reproducibility notes

- Cohort sizes produced by these scripts are MIMIC-IV 2,078 (Arm 1 1,433 / Arm 0 645),
  eICU-CRD 1,757 (1,172 / 585), HiRID 1,115 (697 / 418) and SICdb 328 (220 / 108), matching
  `results/Table1_FourDB_Baseline_Characteristics.csv` and `results/TableS5_*.csv`.
- Cohort construction is deterministic (no random sampling); each script prints per-step
  counts so that a re-run can be diffed against the shipped Table 1.
- Data are read from PhysioNet credentialled copies; no patient-level table is distributed.
