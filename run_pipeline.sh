#!/usr/bin/env bash
# Runs the primer-pair test, step by step, with a log per step in logs/.
#
#   bash run_pipeline.sh              all steps (1-7; SILVA must be downloaded, see README)
#   bash run_pipeline.sh 3 5 6 7      only these steps (e.g. after changing primers/settings)
#   bash run_pipeline.sh check        only check that all tools are installed
#
# Steps: 1 taxonomy | 2 16S reference | 3 specificity check | 4 freshwater reference
#        5 off-target check (with and without sewage) | 6 Excel export | 7 Excel summary
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs

check() {
  local missing=0
  for t in python datasets dataformat samtools barrnap efetch obipcr; do
    if command -v "$t" >/dev/null; then printf "  ok       %s\n" "$t"
    else printf "  MISSING  %s\n" "$t"; missing=1; fi
  done
  python -c "import openpyxl" 2>/dev/null && echo "  ok       openpyxl" || { echo "  MISSING  openpyxl"; missing=1; }
  if (( missing )); then
    echo "Install the missing tools (README: Installation) and run 'conda activate primers'." >&2; exit 1
  fi
}

run() {  # run <log name> <script> [args...]
  local log="logs/$1.log"; shift
  echo; echo "===== $* (log: $log)"
  python "$@" 2>&1 | tee "$log"
}

step() {
  case "$1" in
    1) run 01_species_to_taxonomy scripts/01_species_to_taxonomy.py ;;
    2) run 02_get_16S scripts/02_get_16S.py ;;
    3) run 03_insilico_pcr scripts/03_insilico_pcr.py ;;
    4) [[ -f data/silva/SILVA_144_SSURef.full_metadata.gz ]] || {
         echo "SILVA not found: run 'bash scripts/download_silva.sh' first." >&2; exit 1; }
       run 04_get_freshwater_reference scripts/04_get_freshwater_reference.py ;;
    5) run 05_offtarget_check scripts/05_offtarget_check.py
       run 05_offtarget_check_with_sewage scripts/05_offtarget_check.py --sewage ;;
    6) run 06_export_excel scripts/06_export_excel.py ;;
    7) run 07_summary_excel scripts/07_summary_excel.py ;;
    *) echo "Unknown step: $1 (use 1-7 or 'check')" >&2; exit 1 ;;
  esac
}

echo "Checking tools ..."; check
[[ "${1:-}" == check ]] && exit 0
steps=("$@"); (( ${#steps[@]} )) || steps=(1 2 3 4 5 6 7)
for s in "${steps[@]}"; do step "$s"; done
echo; echo "Done: steps ${steps[*]}. Results in results/, logs in logs/."
