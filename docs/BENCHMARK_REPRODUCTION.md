# Current benchmark reproduction

[Start with the reviewer guide](REVIEWER_GUIDE.md) for installation, tested inputs and Figure S6.

[Reproduce the manuscript benchmarks and supplementary analyses](../reproduce_manuscript/additional_analyses/README.md) from processed inputs. See the output map for scope and limitations.

The [benchmark instructions](../reproduce_manuscript/benchmark_sensitivity/README.md) describe the principal analyses, radius comparisons and transfer tests. The [study map](../reproduce_manuscript/data/STUDY_LIBRARY_MAP.md) distinguishes candidate inputs from assay evidence. See the [label definitions](../reproduce_manuscript/data/label_definitions_exact.tsv) and [verification counts](../reproduce_manuscript/data/label_definition_verification.tsv).

## Interpreting Table S9

[Table S9](../reproduce_manuscript/benchmark_sensitivity/04_resources/TableS9_resources_recorded.csv) reports elapsed time, memory and retained disk space for a separate GSE184962 FASTQ run with a 1 kb search radius and both Null-Z and IntaRNA disabled. The principal benchmarks and all nine search-radius evaluations used 50 dinucleotide shuffles per pair and enabled IntaRNA. Table S9 does not estimate the cost of that configuration. IntaRNA energy is an auxiliary output and does not enter the ADPS score.
