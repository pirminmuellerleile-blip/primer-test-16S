#!/usr/bin/env bash
# SPECIFICITY CHECK, STEP 3b: strictness scan. Runs step 3 again with the last N bases (3' end) of
# each primer protected (no mismatch allowed there), for several N.
# Coverage that disappears at small N = mismatch close to the 3' end (likely
# blocks the PCR); at larger N = mismatch further inside the primer (usually
# still amplifies, with lower efficiency). N >= primer length means "no
# mismatch anywhere" and must give mm2 = mm0 (a check that the option works).
# Output: results/1_specificity_check/strict3_<N>.tsv (+ _species.tsv, _amplicons/) per N,
#         and a summary table results/1_specificity_check/strict3_scan_summary.tsv
set -euo pipefail
N_VALUES="${*:-5 8 9 12 25}"          # CHANGE: e.g.  bash scripts/03b_strict3_scan.sh 3 5 10

for n in $N_VALUES; do
  echo "== strict3 $n"
  python scripts/03_insilico_pcr.py --mm 0 2 --strict3 "$n" --out "results/1_specificity_check/strict3_$n.tsv" | grep ' / '
done

# summary: covered species at mm2 per pair, one column per N (+ mm0 and mm2 without strictness)
python - "$N_VALUES" << 'EOF_PY'
import csv, sys
ns = sys.argv[1].split()
def table(path):
    with open(path) as fh:
        return {(r["Primer name F"], r["Primer name rev"]): r for r in csv.DictReader(fh, delimiter="\t")}
base = table("results/1_specificity_check/primer_test_results.tsv")
scans = {n: table(f"results/1_specificity_check/strict3_{n}.tsv") for n in ns}
with open("results/1_specificity_check/strict3_scan_summary.tsv", "w") as out:
    out.write("\t".join(["Primer name F", "Primer name rev", "Covered mm0", "Covered mm2"]
                        + [f"mm2 strict3={n}" for n in ns]) + "\n")
    for key, r in base.items():
        out.write("\t".join(list(key) + [r["Covered mm0"], r["Covered mm2"]]
                            + [scans[n][key]["Covered mm2"] for n in ns]) + "\n")
print("summary: results/1_specificity_check/strict3_scan_summary.tsv")
EOF_PY
column -t -s$'\t' results/1_specificity_check/strict3_scan_summary.tsv
