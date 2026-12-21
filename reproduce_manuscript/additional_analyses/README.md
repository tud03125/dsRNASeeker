# Reproduce the additional analyses

[Start with the reviewer guide](../../docs/REVIEWER_GUIDE.md) for installation, tested inputs and Figure S6.

Use this folder for the revised Figure 2, Figure S7, equal weighting in Table 2B, and Tables S10–S13. Start at repository root with the documented dsRNASeeker environment. The output directory must be new and outside this checkout.

    bash reproduce_manuscript/additional_analyses/run.sh . ../paper_replay python3

Python needs NumPy, pandas, SciPy, scikit-learn, matplotlib, Pillow, openpyxl and the dsRNASeeker CLI dependencies. The earlier transfer environment is listed in ../benchmark_sensitivity/README.md. Keep assertion checks enabled. Versions can change cross-validation assignments or tie handling. Investigate failed numerical checks before comparing tables.

## Output map

* original/ holds the results of both supplied programs. reference/ holds five regression targets for those programs. CSV comparison uses an absolute tolerance of 1e-9 and reports byte identity separately. PNG rendering depends on the plotting environment.
* Use original/TableS10_ADPS_weights.csv and original/TableS11_score_ablation.csv. The equal-weight Table 2B row is the mean of seven channels in S11. Figure 2 uses that same score. Figure S7 uses cluster overlaps and separate pair counts. The label and cluster denominators differ.
* Use review/TableS12_matched_folds.csv to compare all pairs with inverted pairs under the same radius folds. The original S12 mixes principal and radius splits. Table 2A retains principal folds. This is a subset and rescoring analysis, without regeneration of candidates from reads.
* Use review/TableS13_shared_arms.csv for intervals. The original S13 resamples individual pairs. The companion joins repeated arm IDs before selecting labeled pairs, then samples 46 connected groups with replacement 5,000 times (seed 20261204, both classes required, percentile limits). The existing fixed L2 predictions use pair-level folds. Their intervals condition on the predictions. They do not establish independence of TE loci. See review/shared_arm_checks.csv and label_support/README.md.
* The original generator version for GSE293278 is unconfirmed. cohorts.tsv decodes the original filenames.
* To recreate only the original outputs, run both additional_analyses.py and additional_figures.py with --repo . --out ../original. The complete run.sh is needed for the separate S12 and S13 calculations and checks.

## Which files to use

The current analyses use benchmark_sensitivity/01_benchmarks for principal scores and Table 2A, 02_radius for scoring inputs and radius predictions, and 03_transfer for five-study transfer. For Table S5, join the mapping flag from input_root/mapping_confidence by pair ID to current scores from 01_benchmarks. The older scripts/20_finalize_mapping_confidence_canonical.py uses superseded J2 and Z22 scores. The replay checks AP and ROC-AUC in all six rows, all 24 confidence limits and the valid resample counts. It constructs shared-arm groups before applying the mapping filter and uses 1,000 bootstrap draws. See evidence_checks/ for S5, the direction analysis for Data S3 and a check of the equal-weight row in Table 2B.

The processed workflow checks metrics, refits models and recomputes scores and cluster overlaps. It does not reconstruct raw sequencing, mapping flags, reference annotations, structure calculations, the original homology search, or the stage where each unrepresented cluster was lost. The public workflow and examples describe running new samples separately. The v1.0.7 benchmark directory documents its scoring implementation. A new package version does not date the generation of every input.

## Independence checks

The principal five-fold assignments keep the supplied validation groups together. Five FLAG-ZBP1 arm IDs (11 labeled pairs) and 11 Z22 arm IDs (27 pairs) occur across folds. No J2 arm ID recurs across these folds. S12 uses radius assignments for both rows of each comparison. No shared arm ID crosses those folds among the labeled pairs tested. Sequence similarity may persist. S7 provides the separate connected-locus Z22 check.

check_screen.py uses the supplied FASTA, arm mapping and saved BLAST hits to reconstruct 6,184 target-pair decisions across 20 directed tests. The decisions include 9 exact matches, 75 near matches, 16 unresolved and 6,084 retained. A pair can count in multiple tests. Four short arm records were assessed by exact matching only. The search itself is upstream of this replay.

## Inspect the data

figures/ preserves the supplied Figure 2 and Figure S7 artwork. Inspect the regenerated images in original/ for agreement in curves, values, labels and layout. Rendering software can affect fonts and pixel values.

Start with cohorts.tsv for the identifiers retained for compatibility. Directory names are source identifiers, not software versions. The scripts use repository-relative paths. label_support/ describes the GSE293278 count-level option, the threshold rules and which J2 radii have supporting statistics. Previous score files remain available for comparison. Use the current inputs and commands above for the paper.
