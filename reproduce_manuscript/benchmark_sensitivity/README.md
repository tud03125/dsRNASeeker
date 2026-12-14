# December 2026 manuscript benchmark reproduction

Principal FLAG-ZBP1 (1 kb), J2 (1 kb) and diagnostic Z22 (5 kb), and all nine radius-specific evaluations use Null-Z N=50 and IntaRNA with the archived v1.0.6 scoring implementation. Radius-specific cohorts are not a fixed-label cohort. Transfer uses five study-specific sources; the Z22 transfer endpoint is 28/38, unlike principal 20/38. Previously inspected cohorts are retrospective, not fresh validation.

`01_benchmarks/` includes frozen evidence, labels, grouping and held-out predictions; `02_radius/` includes processed inputs for ADPS replay and radius-specific scores; `03_transfer/` includes portable five-study inputs and predictions, historical reference-arm sequence screen, and input provenance. `05_shared_locus_cv/` records the stricter Z22 fold sensitivity. `04_resources/` retains the historical no-Null-Z/no-IntaRNA resource measurement. `tables/` contains full-precision current results.

From repository root, use the recorded environment (Python 3.11.15, sklearn 1.9.0, pandas 3.0.3 for transfer).

```bash
B=reproduce_manuscript/benchmark_sensitivity
OUT=reproduce_manuscript/reproduced
python "$B/scripts/verify_v107.py" --repo .
python "$B/scripts/01_analyze.py" --inputs "$B/01_benchmarks/inputs" --out "$OUT/benchmarks" --bootstrap 5000 --seed 20261114
python "$B/scripts/plot_Figure2.py" --support "$B" --out "$OUT/Figure2"
python "$B/scripts/regenerate_figureS1.py" --table "$B/tables/TableS2.csv" --out "$OUT/FigureS1"
python main.py supervised-transfer --manifest "$B/03_transfer/manifest.tsv" --output-dir "$OUT/transfer" --mode both --bootstrap 0 --seed 20261011
python "$B/scripts/verify_v107.py" --repo . --transfer-replay "$OUT/transfer"
```

The approved rendered artwork is distinct from alternative plotting layouts. For S2/S4/S5, run `python "$B/scripts/build_artwork_input.py" --repo . --out "$OUT/artwork_input.zip"`, then `python "$B/scripts/render_three_figures.py" "$OUT/artwork_input.zip" "$OUT/supplementary"` followed by `python "$B/scripts/render_FigureS5_compact.py" "$OUT/artwork_input.zip" "$OUT/supplementary"`. Frozen PNG/SVG versions are in `reproduce_manuscript/figures/`. The current artwork inventory supersedes earlier figure versions; no raw FASTQ alignment, original null-shuffle generation or original BLAST search is repeated by these commands. Historical source paths are not required for the processed-input replays.
