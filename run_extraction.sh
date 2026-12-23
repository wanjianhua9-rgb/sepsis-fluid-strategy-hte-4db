#!/usr/bin/env bash
# Reproduce the Direction 1 analytic wide tables for all four databases.
#
#   cp config/paths.example.env config/paths.env && edit it
#   set -a; source config/paths.env; set +a
#   bash run_extraction.sh            # everything
#   bash run_extraction.sh audit      # feasibility audit only
#   bash run_extraction.sh extract    # cohort extraction only
#
# Inputs : credentialed PhysioNet databases (see README)
# Outputs: $DERIVED_DIR/*.csv  (patient-level, git-ignored)
#          $RESULTS_DIR/*.csv  (aggregate Table 1 / audit summaries)
set -euo pipefail

STAGE="${1:-all}"

run_audit() {
  echo "[audit] Step 0 feasibility audit across five databases ..."
  python3 scripts/audit_step0_feasibility.py
  python3 scripts/audit_step0_part2.py
}

run_extract() {
  echo "[extract] MIMIC-IV v3.1 target trial emulation cohort ..."
  python3 scripts/step1_extract_mimic_tte.py
  echo "[extract] eICU-CRD v2.0 + SICdb v1.0.8 ..."
  python3 scripts/step3a_extract_eicu_sicdb_tte.py
  echo "[extract] HiRID v1.1.1 ..."
  python3 scripts/step4a_extract_hirid_raw_tte.py
}

case "$STAGE" in
  audit)   run_audit ;;
  extract) run_extract ;;
  all)     run_audit; run_extract ;;
  *) echo "Usage: bash run_extraction.sh [audit|extract|all]" >&2; exit 1 ;;
esac

echo "Done. Patient-level tables in ${DERIVED_DIR:-derived}/, aggregate tables in ${RESULTS_DIR:-results}/."
