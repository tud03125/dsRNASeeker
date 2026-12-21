# Reproducing the paper

## 1. Check the reported results

Work from the root of the submitted checkout or extracted source archive on Linux with Bash, GNU coreutils and the Python version listed in [the replay requirements](replay-requirements.txt). No private project directory, alignment files, submodule, web service or cluster scheduler is required for this route. Installing packages may require internet access. Use an empty environment. Choose new output paths on each run.

```bash
python3 -m venv ../dsrna-replay-env
source ../dsrna-replay-env/bin/activate
python3 -m pip install -r docs/replay-requirements.txt
python3 -m pip check
bash examples/smoke/run_smoke_test.sh .
python3 reproduce_manuscript/additional_analyses/check_inputs.py
bash reproduce_manuscript/additional_analyses/run.sh . ../paper_replay python3
(cd ../paper_replay && sha256sum -c RESULTS.sha256)
```

The smoke test checks an example ranking, supervised reranking and the CLI. The longer run uses the supplied processed data, checks predictions and writes the results outside the checkout. Expect a final PASS message. Run from an unmodified copy with Python assertions enabled. If a check fails, retain the first failing line, exact commit, Python version and package list. Do not loosen tolerances to obtain a pass.

**Optional count-level check.** With Rscript, edgeR and statmod installed, use the following in place of the longer command. This refits GSE293278 labels from the distributed pair counts. The other label checks use saved statistics or decisions.

```bash
EDGE_REPLAY=1 bash reproduce_manuscript/additional_analyses/run.sh . ../paper_with_counts python3
(cd ../paper_with_counts && sha256sum -c RESULTS.sha256)
```

## 2. Match the files to the claims

| Question | Where to look | What enters the calculation |
|---|---|---|
| Can I recover the main rankings? | [Benchmarks](../reproduce_manuscript/benchmark_sensitivity/README.md), replay folder `benchmarks/` | Candidate evidence, labels and fold assignments. Eight regenerated CSVs are checked against the distributed results. |
| Can I check transfer? | `transfer/` and [the analysis notes](../reproduce_manuscript/additional_analyses/README.md) | Five study inputs. The sequence screen uses saved BLAST hits. Principal Z22 has 20 positives and 38 negatives. Its separate transfer definition has 28 and 38. |
| Which supplementary results belong to this analysis? | [Extended Data](../reproduce_manuscript/extended_data/README.md), replay folders `original/`, `review/` and `evidence_checks/` | Use original S10 and S11, matched-fold S12 and shared-arm S13 for the updated workbook. The earlier S12 and S13 are comparison outputs. Updated Figure 2 and S7 come from `original/`. |
| What do the old filenames mean? | [Cohort key](../reproduce_manuscript/additional_analyses/cohorts.tsv) and [label sources](../reproduce_manuscript/additional_analyses/label_support/README.md) | Audit files are exported tables of candidate features and labels. Their names preserve script compatibility. GSE293278 is a supplementary comparison outside the transfer study set. |
| Which data support the application panels? | [S6 source table](../reproduce_manuscript/additional_analyses/hallmark/FigureS6_plot_data.tsv) | A and B use the mouse FPC outputs. C uses GSE126848 and D uses GSE59717. |

To inspect S6 alone, run the following from the root with the Python dependencies installed. The last command is optional and requires R with dplyr, ggplot2 and stringr.

```bash
mkdir ../paper_panels
python3 reproduce_manuscript/additional_analyses/figure_s6.py ../paper_panels
Rscript reproduce_manuscript/additional_analyses/plot_s6.R ../paper_panels/FigureS6_plot_data.tsv ../paper_panels
```

Each panel shows 15 pathways ordered by adjusted P value and then decreasing absolute normalized enrichment score. The check intersects leading-edge genes with candidate genes in the ranked universe. A blank bubble label indicates zero overlaps. The enrichment concerns the full ranked gene list. Bubble labels describe overlap and do not test enrichment of the candidate genes. [The original R workflow](../reproduce_manuscript/applications/GSE162876_FPC/scripts/run_gene_gsea_candidate_link.R) describes upstream processing. The replay starts with saved enrichment results, ranked lists, candidate sets and metadata. It does not refit DESeq2 or fgsea.

## 3. Run a new study from reads or alignments

Use a separate full installation as described in [the README](../README.md#installation) and the [command reference](CLI_REFERENCE.md). A source ZIP alone may omit the code inside Git submodules. For a full installation clone the corresponding tag or commit with Git and initialize the submodules. Check that the REDItools2 script used by its wrapper is present. Select the reference assembly, genome FASTA, compatible gene annotation and study-specific settings. Use readable local paths in a copy of a template. Replace every example value, including the case and control names in the workflow invocation.

```bash
cp samplesheet.fastq.example.tsv samplesheet.fastq.tsv
cp samplesheet.bam.example.tsv samplesheet.bam.tsv
# Edit the relevant copy before running the corresponding check.
python3 reproduce_manuscript/additional_analyses/check_inputs.py fastq samplesheet.fastq.tsv
python3 reproduce_manuscript/additional_analyses/check_inputs.py bam samplesheet.bam.tsv
```

For single-end reads use `samplesheet.fastq.single_end.example.tsv`. The checks above validate the sheet structure and file accessibility. Check reference compatibility, BAM sorting and indexing, read layout and library assignment separately. The two README examples illustrate new analyses. Reproducing a particular study from raw accessions also requires the original sample and assay mapping, reference versions, preparation steps and label definitions. Ordinary workflow outputs do not supply study-specific assay labels. The processed tests do not validate alignment, feature extraction, upstream label generation for all studies, structure runs, homology searches or a complete raw reconstruction.

## 4. How to interpret the validation

The [label rules](../reproduce_manuscript/data/label_definitions_exact.tsv) and [counts](../reproduce_manuscript/data/label_definition_verification.tsv) describe the principal cohorts. Candidate calling and assay labeling are separate steps.

| Candidate study | Validation evidence | Principal labeled pairs |
|---|---|---|
| GSE308488 (MEF subset of GSE308489), 1 kb | Linked FLAG-ZBP1 RIP and input, case enrichment | 75 positive, 52 negative |
| GSE244103, 1 kb | GSE244104 J2 and input, projected onto the candidate set | 642 positive, 575 negative |
| GSE184962, 5 kb | GSE184964 Z22, input and background, case specificity | 20 positive, 38 negative |

See the [study library map](../reproduce_manuscript/data/STUDY_LIBRARY_MAP.md) for the five studies, evidence for each accession and the two Z22 cohort definitions.

The public entry point uses supplied pair labels for FLAG-ZBP1 and Z22. A rule or checksum alone cannot reconstruct the underlying assay measurements. The transfer folder's `SAMPLE_ACCESSION_INVENTORY.csv` records earlier file references. It is incomplete for reproducing raw library selection. The counts for GSE293278 have a separate [library list](../reproduce_manuscript/additional_analyses/label_support/libraries.tsv).

Principal cross-validation uses supplied groups. Shared repeat arms can cross folds in FLAG-ZBP1 and Z22. The [analysis notes](../reproduce_manuscript/additional_analyses/README.md) give the counts and the separate sensitivity analyses. For Table S6B–C, use the [directed transfer results](../reproduce_manuscript/benchmark_sensitivity/03_transfer/TRANSFER_SEQUENCE_SCREEN_SUMMARY.csv). Each model is trained on one study and applied to a different study. In the prediction file, select evaluation `directed` and panel `raw7`. Panel B includes all labeled test pairs. Panel C uses the same predictions after removing pairs with exact, near or unresolved arm matches against that training study. The screen uses saved sequence alignments. It does not exclude every possible homology.

The separate exploratory analysis trains on four studies at a time. For that analysis, consult [the held-out study results](../reproduce_manuscript/benchmark_sensitivity/03_transfer/outer_source_only_transfer_metrics.csv) and the [source-only selection records](../reproduce_manuscript/benchmark_sensitivity/03_transfer/inner_source_only_candidates.csv). The directed sequence screen does not establish the screening status of the pooled models. Holding one study out of a particular fit does not establish that its data were unseen during method development.

The replay compares all 18 Figure 2 study and method combinations against the benchmark and equal-weight tables. See `original/Figure2_metrics.csv`. Figure S6 also checks the plotted positions on the supplied composite. These are numerical checks. Fonts and rendering may differ across systems.
