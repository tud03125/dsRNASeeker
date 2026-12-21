# GSE293278 labels

The analysis used human HAP1, hg38, expressed 5 kb, ADAR1 knockout versus WT total RNA. Matched J2 dsRNA and total libraries were used for labeling (four libraries per genotype and assay, 16 total). The E912A arm was excluded. See Shin et al., https://doi.org/10.1016/j.celrep.2026.117026. These are secondary analysis labels defined by the dsRNASeeker project. The source article did not assign the pair labels.

statistics.tsv is the pair-indexed subset of raw_pair_labels.tsv from the project v5 label build. v5 identifies this labeling procedure only. The exact source commit of the original candidate generator is unconfirmed. The knockout contrast C is dsRNA relative to total, and I is C minus the corresponding WT contrast on the log2 scale.

* Positive requires C >= 1, C FDR <= 0.05, I >= 0.5 and I FDR <= 0.20.
* Confident negative requires no positive call, maximum normalized CPM >= 1, C <= 0, I <= 0 and C FDR >= 0.20.
* Leave the rest unlabeled, including filtered pairs. Expected states are 18 positive, 53 negative and 1,689 unlabeled.

The default check applies the rule to the existing statistics for all 1,760 pairs. A separate count-level option is available only when counts.tsv, libraries.tsv and the original edgeR program are supplied. These are copies of the original featureCounts matrix (local paths reduced to file names), sample metadata with run accessions, and the v5 program. It fits four groups, with no replicate blocking term. Set EDGE_REPLAY=1 before running run.sh for a new statistical fit with R, edgeR and statmod. Check the log for the R environment. This compares all resulting label states. It does not realign reads, recount arms or prove the original software version.

The project master summary (SHA-256 22704ccf5e1e161a0681f4bcfb301b47b8d94665caf9e64ca553a9d376d245ea) matched the 1,760 candidate IDs, stored scores and seven evidence channels. This comparison used the source project. The public entry point starts from the processed inputs.

## J2 assay labels for GSE244103

verify_j2.py applies the same numerical thresholds above to the GSE244104 assay statistics in J2_original_statistics.tsv.gz. It compares all 14,089 states at 1 kb, including the unlabeled candidates. The source statistics span 18,617 pairs. The J2 source digests in data/label_definitions_exact.tsv correspond to build_rip_pair_ground_truth_general.R and the decompressed J2_original_statistics.tsv.gz. Both are included here without project paths. They support label reconstruction from precomputed contrasts.
At 2 and 5 kb the original pair states, including unlabeled calls, take precedence. Additional pairs use J2_union_statistics.tsv.gz. The replay tests both larger radii.
