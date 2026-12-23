# Analysis Pipeline — code, verification record, and known gaps

This repository ships a runnable pipeline for the four-database target trial emulation of
**early vasopressor + restrictive fluid (Arm 1) vs delayed vasopressor + liberal fluid (Arm 0)**
in septic shock. This page records exactly what runs, what was verified on the authors' machine,
and where a re-run does **not** reproduce the manuscript. Nothing here is aspirational.

## 1. Implemented and runnable

| Step | Script | Input | Output |
| :--- | :--- | :--- | :--- |
| Step 0 — feasibility audit | `scripts/audit_step0_feasibility.py` | raw MIMIC-IV, eICU-CRD, SICdb, HiRID, NWICU | `results/step0_feasibility_summary.json` (generated) |
| Step 0 (part 2) — fast coverage audit | `scripts/audit_step0_part2.py` | eICU-CRD, SICdb, HiRID, NWICU | console report |
| Step 1 — MIMIC-IV cohort | `scripts/step1_extract_mimic_tte.py` | MIMIC-IV v3.1 `hosp/`, `icu/` | `derived/mimic_direction1_tte.csv` (70 cols), `results/mimic_table1_baseline.csv` |
| Step 3a — eICU-CRD + SICdb cohorts | `scripts/step3a_extract_eicu_sicdb_tte.py` | eICU-CRD v2.0, SICdb v1.0.8 | `derived/eicu_direction1_tte.csv` (48 cols), `derived/sicdb_direction1_tte.csv` (43 cols) |
| Step 4a — HiRID cohort | `scripts/step4a_extract_hirid_raw_tte.py` | HiRID v1.1.1 `reference/`, `raw_stage/` | `derived/hirid_direction1_tte.csv` (37 cols) |
| Step 2 — estimation | `scripts/step2_five_feature_aipw_hte_meta.py` | the four `derived/` tables | 5-fold cross-fitted AIPW + overlap weighting, IVW/DL pooling, frozen 5-feature CATE (lactate, SBP, MAP, age, creatinine), zero-shot BLP (HC1) and RATE/AUTOC (500 bootstrap), univariate modifier meta-analysis, E-values → `results/reproduced_5feature_modifier_meta.csv` |
| Step 5 — main figures | `scripts/step5_generate_main_figures.py` | `derived/` + `results/Step4_FourDB_Effect_Modifier_MetaAnalysis.csv` | Figures 1–4 (PNG 300 dpi + PDF) |
| Step 6 — supplementary figures | `scripts/step6_generate_supp_figures_and_ga.py` | `derived/` + the supplementary DOCX (tables S1–S9) via `SUPP_DOCX` | Figures S1–S4 + 920×300 graphical abstract |

All scripts resolve paths through `scripts/_paths.py`; none contains a hard-coded local path.
`bash run_all.sh` chains extraction → estimation → figures.

## 2. Verification record (run on 2026-12-23)

Environment: Python 3.9, pandas 2.3.3, scikit-learn 1.6.1, matplotlib, python-docx, Pillow.

| Check | Result |
| :--- | :--- |
| `python -m py_compile scripts/*.py` | pass (8/8) |
| `step2_five_feature_aipw_hte_meta.py` | runs to completion on the four `derived/` tables |
| `step5_generate_main_figures.py` | regenerates Figures 1–4 (PNG + PDF) |
| `step6_generate_supp_figures_and_ga.py` | regenerates S1, S2, S3, S4 and the 920×300 abstract |

## 3. Where a re-run does NOT reproduce the manuscript

The extraction scripts are deterministic and were re-executed. Two of the four cohorts match the
manuscript exactly; two do not, and the difference is not a rounding artefact.

| Database | Manuscript N (Arm 1 / Arm 0) | N produced by the shipped extraction | Status |
| :--- | :--- | :--- | :--- |
| eICU-CRD 2.0 | 1,757 (1,172 / 585) | 1,757 (1,172 / 585) | exact match |
| HiRID 1.1.1 | 1,115 (697 / 418) | 1,115 (697 / 418) | exact match |
| MIMIC-IV 3.1 | 2,078 (1,433 / 645) | 3,035 classified (1,694 / 1,341); 2,088 with all five model features observed (1,233 / 855) | not reproducible |
| SICdb 1.0.8 | 328 (220 / 108) | 239 (48 / 191) | not reproducible; arm split inverted |

Consequences for the estimates. Re-running `step2` on the shipped tables yields:

| Quantity | Manuscript | Re-run on shipped tables |
| :--- | :--- | :--- |
| Pooled four-database RD | +0.65% (FE, 95% CI −2.27 to +3.57, I² = 55.2%) | +4.44% (FE, P = 0.0001, I² = 91.2%) |
| Pooled external BLP slope | +0.941 (0.178 to 1.704), P = 0.0156 | +0.612, P = 0.0289, I² = 12.4% |
| Pooled external AUTOC | +2.69% (one-sided P = 0.045) | +2.38% (I² = 35.4%) |

Interpretation, stated plainly: the derived tables distributed from the working directory are not
the exact tables behind the submitted estimates. The clearest single cause is SICdb, where the
shipped extraction assigns 48 patients to Arm 1 whereas the manuscript reports 220; MIMIC-IV is
also classified more liberally (3,035 vs 2,078). Because the arm-assignment rule interacts with
cohort size, the pooled effect and its heterogeneity move accordingly.

Anyone who needs the submitted numbers must therefore treat `results/Table1_*.csv`,
`results/Step4_*.csv`, `results/TableS8_*.csv`, `results/TableS9_*.csv` and `figures/` as the
record of the analysis, and treat the scripts here as the cohort-construction and estimation
machinery — not as a bit-for-bit replication package.

## 4. Step 6 caveat

Figure S3 panel A plots quartile-specific AIPW risk differences for *HiRID primary* and *HiRID
lactate >2 mmol/L*. That block lived in the supplementary DOCX at submission time; in the current
`Additional_File.docx` the table carrying it is no longer present, so the script now emits a
warning, skips that single panel, and still builds S1, S2, S3 panels B–C, S4 and the graphical
abstract. To restore panel A, supply a DOCX (or extend the script) containing a four-row,
seven-column quartile block per subgroup. Panels that were previously hard-coded numerically are
untouched.

## 5. Reproducibility notes

- Cohort construction is deterministic (no random sampling); each script prints per-step counts so
  a re-run can be diffed against `results/Table1_FourDB_Baseline_Characteristics.csv`.
- Step 2 uses a fixed seed (42) for the cross-fitting folds and the 500 bootstrap resamples.
- Data are read from PhysioNet-credentialled copies; no patient-level table is distributed.
