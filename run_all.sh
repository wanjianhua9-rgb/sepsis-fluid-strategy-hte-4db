#!/usr/bin/env bash
set -euo pipefail

# End-to-end reproducible pipeline (requires credentialed PhysioNet datasets)
# Copy config/paths.example.env -> config/paths.env and export paths first.

echo "[1/4] Running four-database cohort extraction..."
bash run_extraction.sh

echo "[2/4] Running 5-feature AIPW, zero-shot HTE validation, and four-database meta-analysis..."
python3 scripts/step2_five_feature_aipw_hte_meta.py

echo "[3/4] Generating publication main figures (Figures 1-4)..."
python3 scripts/step5_generate_main_figures.py

echo "[4/4] Generating supplementary figures (Figures S1-S4) and 920x300 Graphical Abstract..."
python3 scripts/step6_generate_supp_figures_and_ga.py

echo "Pipeline completed cleanly."
