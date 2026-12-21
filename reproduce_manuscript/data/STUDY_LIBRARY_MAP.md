# Study samples and evidence for assay labels

[Download the library map](STUDY_LIBRARY_MAP.tsv). Each row represents one study, material, condition and replicate assignment. The [reviewer workflow](../../docs/REVIEWER_GUIDE.md) uses processed data. The map explains how these data relate to public studies. It is not a sample sheet for running the pipeline.

## How to read the map

The 18 principal inputs and 10 additional transfer inputs identify samples used to generate candidates. The six FLAG inputs appear in both FASTQ and BAM records and count once each. The 36 assay rows describe additional sources of evidence for labeling. Some controls already appear among the candidate inputs. Do not add the two groups to count biological subjects. [GSE293278](../additional_analyses/label_support/libraries.tsv) has its own 16-library table.

The benchmark key links a row to a study in the analysis. Use the GEO series column to locate the underlying data. GSM identifies a sample, SRX an experiment and SRR a sequencing run. The design and matched-record columns distinguish prior assignments from identifiers recovered in project records. Blank fields indicate no identifier from that source. Comma-separated identifiers form sets within a replicate. Their position does not establish an individual GSM-to-SRR pairing or merge order.

| Evidence | What the record establishes |
|---|---|
| CANDIDATE_SOURCE_LISTS | Both mate lists identify one paired-end FASTQ set for the candidate input. The file sizes agree with the saved source metadata. |
| ASSAY_DESIGN_ID | The six IP identifiers occur in the saved assay design files. These files document the design, without authenticating read contents. |
| SELECTED_ROW | A selected-run record associates the library with a public run. |
| PUBLIC_ID_LINKS | Run metadata links two technical records to a replicate. Both merged mate sizes equal the corresponding sums in the saved file listing. Sizes alone cannot establish file contents. |
| ASSAY_MANIFEST | An assay sample sheet groups the listed runs. |
| FASTQ_SHEET | Both mate names on the sample sheet identify the run. |

## Study-specific interpretation

- **FLAG-ZBP1**. [GSE308489](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308489) includes the [GSE308488 MEF study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308488). The six input libraries each have two technical sequencing sets with different STAR input counts. The recorded FASTQ sources for generating candidates correspond to the first set (S136–S141). The second set (S16–S21) is absent from these source lists. For assay labeling, the merge record in each of the 12 BAM headers names both technical sets. The count columns and assay assignments agree with the six FLAG IP and six input libraries. All 878 pair identifiers and label states matched the distributed reference in both run variants (75 positive, 52 negative and 751 unlabeled). This evaluation does not establish how using both technical sets for discovery would affect the rankings. These technical sets do not increase the number of biological replicates. The input libraries are shared across the discovery and labeling steps. The public study accessions identify the biological samples and do not by themselves specify the local FASTQ subset.
- **J2**. GSE244103 contributed total RNA from H446 cells. GSE244104 supplied the J2 and input comparison. In GSE220315, the candidate and immunoprecipitation libraries are distinct.
- **Z22**. The IFNβ comparison uses 0 and 48 h. GSE184962 supplies candidate inputs and GSE184964 supplies Z22 and IgG evidence. The principal condition-specific analysis contains 58 labeled pairs (20 positive and 38 negative). The transfer analysis uses 66 (28 positive and 38 negative). GSE307540 is the separate PlaB comparison.

For FLAG-ZBP1 and Z22, the public replay starts with supplied pair labels. For J2, it checks thresholds and label projection from supplied assay statistics. None of these metadata matches independently establishes which reads entered a final count or fit. See the [label definitions](label_definitions_exact.tsv) and [analysis notes](../additional_analyses/README.md).
