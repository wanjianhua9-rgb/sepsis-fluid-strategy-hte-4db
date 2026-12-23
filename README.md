# Vascular Tone and Perfusion Phenotypes Govern Optimal Early Vasopressor Versus Fluid Resuscitation Strategy in Septic Shock

> **Analysis code, aggregate results, and publication figures** for the *Critical Care* research article:
> **"Vascular Tone and Perfusion Phenotypes Govern Optimal Early Vasopressor Versus Fluid Resuscitation Strategy in Septic Shock: A Four-Database Cross-Continental Target Trial Emulation and Heterogeneous Treatment Effect Analysis"**
> *(STROBE & Hernán–Robins Target Trial Emulation · N = 5,278 across 4 ICU databases and 2 continents · 5-Feature Parsimonious Physiology–Perfusion Model · MIT License)*
> *(中文文档见 [README_zh.md](README_zh.md))*

![Graphical Abstract](figures/Graphical_Abstract_Illustrated.jpg)

## Key Verified Findings

| Analysis Component | Cohort / Scope | Primary Estimate (95% CI) | P Value | Heterogeneity ($I^2$) |
| :--- | :--- | :--- | :---: | :---: |
| **Pooled Four-Database ATE** | 4 ICU Databases ($N = 5,278$) | Fixed-effect RD **+0.65%** (−2.27% to +3.57%)<br>Random-effects RD **+1.04%** | 0.665<br>0.667 | 55.2% |
| **5-Feature Zero-Shot BLP** | 3 External Cohorts ($n = 3,200$) | Pooled BLP slope **+0.941** (+0.178 to +1.704) | **0.0156** | **0.0%** |
| **5-Feature Zero-Shot AUTOC** | 3 External Cohorts ($n = 3,200$) | Pooled AUTOC **+2.69%** | **0.045** (1-sided) | **0.0%** |
| **5 Concordant Modifiers** | All 4 Databases ($N = 5,278$, 4/4 concordance) | MAP **−3.98%** ($P=0.0087$); DBP **−3.48%** ($P=0.0166$); SBP **−3.33%** ($P=0.0248$); Lactate **+3.32%** ($P=0.0243$); DSI **+3.74%** ($P=0.0279$) | All < 0.03 | **0.0%** |

- **Exposure contrast (`tte_arm`)**: **Arm 1** = early vasopressor ≤ 2 h + restrictive 0–6 h fluid ≤ 1,000 mL; **Arm 0** = delayed vasopressor > 2 h + liberal 0–6 h fluid > 1,500 mL.
- **Frozen 5-Feature Model**: Trained exclusively in MIMIC-IV 3.1 ($n = 2,078$) using only five bedside physiology–perfusion variables (**lactate, SBP, MAP, age, creatinine**) and evaluated **zero-shot** without local recalibration in eICU-CRD 2.0 ($n = 1,757$), HiRID 1.1.1 ($n = 1,115$), and SICdb 1.0.8 ($n = 328$).

## Reproducibility Status (verified 2026-12-23)

All eight scripts execute; the cohort extraction was re-run and compared with the published cohorts.

| Database | Published N (Arm 1 / Arm 0) | Re-extracted N | Status |
| :--- | :--- | :--- | :--- |
| eICU-CRD 2.0 | 1,757 (1,172 / 585) | 1,757 (1,172 / 585) | exact |
| HiRID 1.1.1 | 1,115 (697 / 418) | 1,115 (697 / 418) | exact |
| MIMIC-IV 3.1 | 2,078 (1,433 / 645) | 3,035 classified (1,694 / 1,341) | differs |
| SICdb 1.0.8 | 328 (220 / 108) | 239 (48 / 191) | differs |

Re-running `step2` therefore reproduces the estimation machinery but not the submitted point estimates (pooled RD +4.44% vs +0.65%; external BLP +0.612 vs +0.941). The tables in `results/` and the figures in `figures/` are the record of the submitted analysis. `docs/ANALYSIS_PIPELINE.md` §3 documents the discrepancy in full, including which check passed and which did not.

## Repository Structure

```text
sepsis-fluid-strategy-hte-4db/
├── README.md                                        # English documentation
├── README_zh.md                                     # Chinese documentation
├── LICENSE                                          # MIT License
├── CITATION.cff                                     # Machine-readable citation metadata
├── requirements.txt                                 # Python dependencies
├── run_extraction.sh                                # Step 0-4a cohort extraction runner
├── run_all.sh                                       # Full end-to-end pipeline runner
├── config/
│   └── paths.example.env                            # Environment variable template for PhysioNet paths
├── docs/
│   ├── ANALYSIS_PIPELINE.md                         # Statistical & emulation methodology
│   └── DATA_DICTIONARY.md                           # Analytic wide-table schema
├── scripts/
│   ├── _paths.py                                    # Portable path resolver (zero hardcoded paths)
│   ├── audit_step0_feasibility.py                   # Multi-database schema & feasibility audit (Part 1)
│   ├── audit_step0_part2.py                         # Multi-database feasibility audit (Part 2)
│   ├── step1_extract_mimic_tte.py                   # MIMIC-IV 3.1 pure-shock TTE extraction
│   ├── step3a_extract_eicu_sicdb_tte.py             # eICU-CRD 2.0 & SICdb 1.0.8 TTE extraction
│   ├── step4a_extract_hirid_raw_tte.py              # HiRID 1.1.1 high-frequency TTE extraction
│   ├── step2_five_feature_aipw_hte_meta.py          # 5-feature AIPW, zero-shot BLP/AUTOC, IVW/DL meta-analysis
│   ├── step5_generate_main_figures.py               # Publication Figures 1-4 (Times New Roman, 300 DPI)
│   └── step6_generate_supp_figures_and_ga.py        # Supplementary Figures S1-S4 & 920x300 Graphical Abstract
├── results/
│   ├── Table1_FourDB_Baseline_Characteristics.csv   # Four-database baseline summary
│   ├── Step4_FourDB_Validation_Summary.csv          # 5-feature zero-shot external validation summary
│   ├── Step4_FourDB_Effect_Modifier_MetaAnalysis.csv# Four-database effect-modifier meta-analysis
│   ├── TableS8_Sensitivity_Guardrails_Summary.csv   # Harmonized endpoints & leave-SICdb-out guardrails
│   └── TableS9_Endpoint_and_Policy_Details.csv      # Endpoint-specific ATE, BLP, and policy risk reduction
└── figures/
    ├── Graphical_Abstract_Illustrated.jpg/.pdf      # 16:9 Editorial Illustrated Graphical Abstract
    ├── Graphical_Abstract_920x300.png               # 920x300 px Critical Care online banner
    ├── Figure1_Cohort_Flow_Separation_Balance.png   # Figure 1
    ├── Figure2_ATE_Calibration_RCT_Benchmark.png    # Figure 2
    ├── Figure3_ZeroShot_HTE_Transportability.png    # Figure 3
    ├── Figure4_Effect_Modifiers_Phenotype_Map.png   # Figure 4
    ├── FigureS1_Covariate_Balance_LovePlot.png      # Figure S1
    ├── FigureS2_Propensity_Score_Overlap.png        # Figure S2
    ├── FigureS3_Sensitivity_Analyses.png            # Figure S3
    └── FigureS4_Bulletproof_Sensitivity_and_DCA.png # Figure S4
```

## Quick Start

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Configure local PhysioNet database directories (credentialed access required)
cp config/paths.example.env config/paths.env
# Edit config/paths.env with your local MIMIC-IV, eICU-CRD, HiRID, and SICdb paths, then:
set -a; source config/paths.env; set +a

# 3. Run full pipeline (cohort extraction -> 5-feature AIPW/HTE/meta -> publication figures)
bash run_all.sh

# Figures S1-S4 additionally read the supplementary tables from the submission DOCX;
# point SUPP_DOCX at your local copy of Additional_File_1_Supplementary_Material.docx
export SUPP_DOCX=/path/to/Additional_File_1_Supplementary_Material.docx
python3 scripts/step6_generate_supp_figures_and_ga.py
```

## Data Governance & Privacy

No patient-level records or credentialed PhysioNet tables are stored in this repository. All patient-level derived files (`derived/`, `data/`) are excluded via `.gitignore`. Researchers with approved PhysioNet credentialing for MIMIC-IV v3.1, eICU-CRD v2.0, HiRID v1.1.1, and SICdb v1.0.8 can rebuild the analytic cohorts, re-estimate the effects, and regenerate the figures; see the reproducibility status above for the two cohorts whose re-extraction does not match the published counts.
