#!/usr/bin/env bash
# Usage: bash run.sh REPOSITORY_ROOT NEW_OUTPUT_DIRECTORY [python]
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo "Supply repository root and a new output directory" >&2; exit 2; }
A=$(cd "$(dirname "$0")" && pwd -P)
R=$(cd "$1" && pwd -P)
P=$(command -v "${3:-python3}")
export PATH="$(dirname "$P"):$PATH"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
unset PYTHONOPTIMIZE PYTHONPATH
mkdir "$2"
O=$(cd "$2" && pwd -P)
export MPLCONFIGDIR="$O/.matplotlib"
cd "$R"
B=reproduce_manuscript/benchmark_sensitivity
C=reproduce_manuscript/data/candidate_generation_capture
test -f "$B/scripts/verify_v107.py"
"$P" - <<'PY'
import sys,platform
from importlib.metadata import version
print(platform.platform(),sys.version)
for x in ('numpy','scipy','pandas','scikit-learn','matplotlib','Pillow'):
    print(x,version(x))
PY
bash examples/smoke/run_smoke_test.sh "$R"
"$P" "$B/scripts/01_analyze.py" --inputs "$B/01_benchmarks/inputs" --out "$O/benchmarks" --bootstrap 5000 --seed 20261114
"$P" main.py supervised-transfer --manifest "$B/03_transfer/manifest.tsv" --output-dir "$O/transfer" --mode both --bootstrap 0 --seed 20261011
"$P" "$B/scripts/verify_v107.py" --repo "$R" --transfer-replay "$O/transfer"
for w in 1000 2000 5000; do
  "$P" reproduce_manuscript/scripts/candidate_generation_capture.py \
      --positive-bed "$C/GSE308488_dsRNA_cluster_intervals.sorted.bed" \
      --positive-id-list "$C/GSE308488_FLAG_HSV1_positive_cluster_ids.txt" \
      --candidate-arms-bed "$C/GSE308489_w${w}.candidate_arms.bed" \
      --dataset-id "GSE308488_FLAG_ZBP1_w$w" --outdir "$O/capture/$w"
done
"$P" "$A/additional_analyses.py" --repo "$R" --out "$O/original"
"$P" "$A/additional_figures.py" --repo "$R" --out "$O/original"
extra=()
if [[ ${EDGE_REPLAY:-0} == 1 ]]; then
  L="$A/label_support"
  "${D8_RSCRIPT:-Rscript}" -e 'print(packageVersion("edgeR"));sessionInfo()'
  "${D8_RSCRIPT:-Rscript}" "$L/build_rip_pair_ground_truth_general.R" --counts "$L/counts.tsv" --metadata "$L/libraries.tsv" \
    --control WT --case ADAR1_KO --input-assay total --ip-assay dsRNA --out "$O/edge_labels.tsv" 2>&1 | tee "$O/edge.log"
  if grep -q 'dispersion estimation failed' "$O/edge.log"; then echo "Review fallback dispersion before proceeding" >&2; exit 1; fi
  extra+=(--edge-result "$O/edge_labels.tsv")
fi
"$P" "$A/reconcile.py" --repo "$R" --out "$O" "${extra[@]}"
"$P" "$A/check_mapping_and_direction.py" "$R" "$O"
"$P" "$A/verify_j2.py" "$R"
"$P" "$A/check_screen.py" "$R"
(cd "$A/hallmark"; sha256sum -c --quiet SHA256SUMS.txt)
"$P" "$A/figure_s6.py" "$O"
"$P" "$A/check_workbook.py" "$R" "$O"
(cd "$O"; sha256sum original/*.csv original/*.png review/* evidence_checks/* FigureS6_plot_data.tsv benchmarks/*.csv transfer/all_predictions.csv > RESULTS.sha256)
echo "PASS processed replay. Inspect original/ and review/ separately."
