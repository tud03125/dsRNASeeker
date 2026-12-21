# dsRNASeeker — Extended Data S1–S5

These files accompany the dsRNASeeker manuscript and
provide numerical results and supporting benchmark data.

Source code: https://github.com/tud03125/dsRNASeeker

## Extended Data contents

Data S1: Tie-aware precision at k, including expected
precision and bounds for tied rankings.

Data S2: Binary dsRNAscan two-arm-match enrichment,
including candidate counts, positive prevalence,
enrichment estimates and Fisher's exact tests.

Data S3: Evidence-direction analysis for the
condition-specific Z22 benchmark.

Data S4: FLAG-ZBP1 candidate-generation capture at
different TE-pair search radii.

Data S5: Principal benchmark metrics, grouped-bootstrap
uncertainty, paired comparator tests, genomic orientation,
radius sensitivity, rank stability, cross-study transfer
and computational resource measurements.

Machine-readable CSV versions of the twelve Data S5 numerical worksheets are available in the reproducibility archive under reproduce_manuscript/extended_data/DataS5_source_tables/.

## Benchmark configurations

Principal FLAG-ZBP1 (1 kb), J2 (1 kb) and condition-specific Z22 (5 kb), and all nine radius-specific evaluations use common-reference sequence extraction, Null-Z N=50, IntaRNA and the v1.0.6 scoring implementation. Common-reference extraction preserves relative inverted orientation; it does not establish transcript of origin. The five-study transfer analysis retains study-specific sources for the two additional cohorts and is not a uniform five-study Null-Z experiment.

## Data S2: Evaluation cohorts

The dataset accession and analysis_variant columns jointly
identify each evaluation cohort. The following counts apply
specifically to the binary dsRNAscan enrichment analysis.

| Dataset | Analysis variant | Positive | Negative | Scope |
|---|---|---:|---:|---|
| GSE308489 | w1000_standardized | 75 | 52 | Principal FLAG benchmark |
| GSE244103 | w1000_standardized | 642 | 575 | Principal J2 benchmark |
| GSE184962_4 | w1000_standardized | 5 | 3 | Z22 radius diagnostic |
| GSE184962_4 | w5000_expanded | 20 | 38 | Condition-specific Z22 principal benchmark |
| GSE220315 | frozen_august | 65 | 39 | Additional comparator analysis |
| GSE244104 | frozen_august | 444 | 239 | Separate comparator cohort |
| GSE293278 | frozen_august | 18 | 53 | Additional comparator analysis |
| GSE307540 | frozen_august | 4 | 14 | Separate comparator cohort |
| GSE267104 | prospective_primary | 3 | 308 | Additional comparator analysis |

The additional comparator analyses are not additional
principal benchmarks.

The GSE307540 comparator cohort (4 positive, 14 negative)
is distinct from the broader transfer cohort
(18 positive, 14 negative) in Table S6.

The GSE244104 comparator cohort (444 positive, 239 negative)
is distinct from the GSE244103 principal J2 benchmark
(642 positive, 575 negative).

For GSE184962, the broader case-enrichment transfer
endpoint (28 positive, 38 confident-negative) is distinct
from the condition-specific principal benchmark
(20 positive, 38 confident-negative).

Counts and enrichment estimates must be interpreted within
their respective evaluation cohorts.

The analysis_variant identifiers are retained from the
archived data to preserve source traceability. The additional
comparator rows should not be interpreted as using identical
label definitions to the principal or transfer benchmarks.

## File integrity

SHA256_MANIFEST.tsv records the SHA-256 checksum of every
data and documentation file in this package, excluding
the checksum manifest itself.

The first eight numerical sheets are retained. The four added sheets cover S10 weights, S11 contrasts including Table 2B equal weighting, S12 matched radius folds and S13 shared-arm intervals. The S13 supervised split is pair-level. The root manifest covers the six top-level documents and data files. The source-table directory has a separate checksum file.
