# Data Dictionary — Direction 1 Four-Database Target Trial Emulation

This document describes the cohort definition, exposure contrast, exclusion flags and the
columns of the analytic wide tables produced by `scripts/step1_*`, `step3a_*` and `step4a_*`.
The tables themselves are patient-level and are therefore **not** distributed with this
repository; they are regenerated locally from credentialed PhysioNet databases.

## 1. Cohort definition (Sepsis-3 / ARISE-FLUIDS aligned)

Applied consistently across databases, with the operational proxies listed per source:

| Element | Operational definition |
| :--- | :--- |
| Adult ICU admission | age ≥ 18 years; first ICU stay per patient (per hospital stay in eICU-CRD) |
| Sepsis | MIMIC-IV: ICD-9 995.91/995.92/785.52/038.x or ICD-10 A40.x/A41.x/R65.2; eICU-CRD: `apacheadmissiondx` sepsis / septic shock; SICdb: ICD-10 sepsis codes; HiRID: IV antibiotic within 24 h as infection surrogate |
| Septic shock | Septic admission with vasopressor exposure and shock physiology |
| Vasopressor exposure | Continuous noradrenaline / adrenaline / vasopressin infusion with dose > 0 within the first 24 h (`vaso_first_h` records the hour of first infusion) |
| Shock physiology | Within the first 6 h: lactate > 2.0 mmol/L **or** MAP < 65 mmHg (`has_hypo_6h`) |
| Exclusions | Cardiogenic shock (`excl_cardiogenic`) and haemorrhagic shock (`excl_haemorrhage`) admissions are flagged and excluded from the primary cohort |

## 2. Exposure contrast (`tte_arm`)

| Arm | Label | Definition |
| :--- | :--- | :--- |
| 1 | Early vasopressor + restrictive fluid | `vaso_first_h ≤ 2.0` **and** `fluid_resus_6h_ml ≤ 1000` mL |
| 0 | Delayed vasopressor + liberal fluid | `vaso_first_h > 2.0` **and** `fluid_resus_6h_ml > 1500` mL |
| −1 | Unclassified / neither | Retained in the table with `tte_arm = -1`; excluded from the primary contrast |

SICdb additionally carries a European-adapted arm (`SICdb_EU` in the result tables) because
cumulative fluid recording there begins before ICU admission; that adaptation is built in
`scripts/step3a_extract_eicu_sicdb_tte.py`.

## 3. Analytic table columns

### 3.1 Identifiers (MIMIC-IV / eICU-CRD only)
`stay_id`, `subject_id`, `hadm_id` (MIMIC-IV) / `hospital_id` (eICU-CRD). These columns are the
reason the derived tables must never be committed; `derived/` is git-ignored.

### 3.2 Exposure, case-mix and exclusions
`tte_arm`, `septic_shock_icd`, `has_vaso_24h`, `has_hypo_6h`, `vaso_first_h`,
`fluid_resus_6h_ml`, `fluid_resus_24h_ml`, `fluid_resus_6h_mlkg`, `fluid_total_24h_ml`,
`fluid_pre_icu_ml`, `bal_cryst_24h_ml`, `ns_24h_ml`, `alb_24h_ml`, `uo_6h_ml`, `uo_24h_ml`,
`age`, `sex_male`, `weight_kg`, `chf`, `ckd`, `cirrhosis`, `copd`, `diabetes`,
`hypertension`, `malignancy`, `inf_pulm`, `inf_abd`, `inf_uti`, `excl_hemorrhage`,
`excl_cardiogenic`.

### 3.3 Day-1 physiology and laboratory block
`hr`, `sbp`, `dbp`, `map`, `min_map_0_6h`, `pulse_pressure`, `shock_index`,
`diastolic_shock_index`, `rr`, `spo2`, `fio2`, `temp_c`, `pf_ratio`, `sf_ratio`, `lactate`,
`creatinine`, `bun`, `bun_cr_ratio`, `albumin`, `chloride`, `sodium`, `potassium`,
`bicarbonate`, `wbc`, `hemoglobin`, `hematocrit`, `platelets`, `bilirubin`, `ph`, `pao2`,
`base_excess`, `glucose`.

Columns absent from a given source are emitted as empty fields rather than imputed, so that
missingness remains explicit (MIMIC-IV: 70 columns; eICU-CRD: 48; SICdb: 43; HiRID: 37).

### 3.4 Outcomes
| Column | Definition | Available in |
| :--- | :--- | :--- |
| `mort_28d` | All-cause death within 28 days of ICU admission | all four databases |
| `mort_90d` | All-cause death within 90 days | MIMIC-IV only |
| `mort_hosp` | In-hospital death | all four databases |
| `aki_prog_7d` | KDIGO AKI stage progression within 7 days | MIMIC-IV only |
| `icu_los_days` | ICU length of stay (days) | all four databases |

## 4. Cross-database unit harmonisation

| Variable | Source unit | Conversion |
| :--- | :--- | :--- |
| Creatinine (SICdb, HiRID) | µmol/L | ÷ 88.4 → mg/dL |
| Bilirubin (SICdb, HiRID) | µmol/L | ÷ 17.1 → mg/dL |
| Haemoglobin (HiRID) | g/L | ÷ 10.0 → g/dL |
| Fluid volumes (SICdb, HiRID) | mL per recorded interval | aggregated to 6 h and 24 h windows anchored at ICU admission |

eICU-CRD additionally applies a hospital-level intake/output completeness QC before a unit's
patients enter the fluid-resuscitation contrast; the QC rule is implemented in
`scripts/step3a_extract_eicu_sicdb_tte.py`.
