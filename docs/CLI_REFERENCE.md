# dsRNASeeker command reference

Use `python3 main.py` for `dsRNASeeker` in these examples. Defaults are parser values before runtime inference. See [the reviewer guide](REVIEWER_GUIDE.md) for study-specific inputs.

```text
usage: dsRNASeeker [-h]
                   {workflow,run,summary,delta,check,zrna,molecule-model,supervised-benchmark,supervised-transfer,robustness}
                   ...

Condition-agnostic TE-pair dsRNA discovery pipeline.

positional arguments:
  {workflow,run,summary,delta,check,zrna,molecule-model,supervised-benchmark,supervised-transfer,robustness}
    workflow            Run end-to-end workflow from FASTQ/BAM through alignment, TE
                        analysis, rMATS, RNA editing, dsRNASeeker, delta, and zrna.
    run                 Run one condition through module-driven execution.
    summary             Build fused summary across case/control using per-condition
                        outputs.
    delta               Build delta table across case/control outputs.
    check               Check runtime dependencies, files, and samplesheet.
    zrna                Annotate inverted TE-pair dsRNA candidates with A-form support
                        and Z-RNA propensity.
    molecule-model      Annotate candidates with conservative
                        intramolecular/intermolecular compatibility.
    supervised-benchmark
                        Run manifest-driven nested grouped and leave-one-study-family-
                        out supervised evaluation.
    supervised-transfer
                        Native directed and source-only study transfer
    robustness          Build label-free ranking-robustness diagnostics from an existing
                        summary; does not rerun alignment, coverage, energetics,
                        editing, or pairing.

options:
  -h, --help            show this help message and exit
```

## workflow

```text
usage: dsRNASeeker workflow [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                            --control-label CONTROL_LABEL --samplesheet SAMPLESHEET
                            [--input-mode {fastq,bam}] --fasta FASTA --gtf GTF
                            [--te-gtf TE_GTF]
                            [--strandedness {auto,forward,reverse,unstranded,fr-firststrand,fr-secondstrand}]
                            [--paired] [--single-end] [--read-length READ_LENGTH]
                            [--threads THREADS] [--force] [--quiet] [--verbose]
                            [--infer-fastq-records INFER_FASTQ_RECORDS]
                            [--infer-experiment-exe INFER_EXPERIMENT_EXE]
                            [--strandedness-bed STRANDEDNESS_BED]
                            [--strandedness-sample-size STRANDEDNESS_SAMPLE_SIZE]
                            [--stranded-threshold STRANDED_THRESHOLD]
                            [--unstranded-threshold UNSTRANDED_THRESHOLD]
                            [--strandedness-fallback {unstranded,forward,reverse,error}]
                            [--star-index STAR_INDEX] [--build-star-index]
                            [--sjdb-overhang SJDB_OVERHANG] [--skip-te-analysis]
                            [--te-mode {advanced}] [--te-genome TE_GENOME]
                            [--te-rmsk-rds TE_RMSK_RDS] [--te-force-rebuild-rmsk]
                            [--te-use-strand] [--te-ignore-strand]
                            [--te-yield-size TE_YIELD_SIZE]
                            [--te-min-max-count TE_MIN_MAX_COUNT]
                            [--te-shrink-type {ashr,none}]
                            [--te-txdb-package TE_TXDB_PACKAGE]
                            [--te-txdb-gtf TE_TXDB_GTF] [--te-txdb-rds TE_TXDB_RDS]
                            [--te-orgdb-package TE_ORGDB_PACKAGE]
                            [--te-feature-type TE_FEATURE_TYPE]
                            [--te-attribute TE_ATTRIBUTE] [--te-padj-max TE_PADJ_MAX]
                            [--te-lfc-min TE_LFC_MIN]
                            [--te-candidate-mode {strict,expressed}]
                            [--te-candidate-min-mean TE_CANDIDATE_MIN_MEAN]
                            [--te-candidate-padj-max TE_CANDIDATE_PADJ_MAX]
                            [--te-candidate-lfc-min TE_CANDIDATE_LFC_MIN]
                            [--featurecounts-exe FEATURECOUNTS_EXE] [--skip-rmats]
                            [--rmats-exe RMATS_EXE] [--rmats-track {JC,JCEC}]
                            [--rmats-fdr-max RMATS_FDR_MAX]
                            [--rmats-overlap-slop RMATS_OVERLAP_SLOP]
                            [--rmats-interval-mode {intron_body,event_span}]
                            [--rmats-cstat RMATS_CSTAT]
                            [--rmats-min-intron-length RMATS_MIN_INTRON_LENGTH]
                            [--rmats-max-exon-length INT|auto]
                            [--rmats-libtype {None,fr-unstranded,fr-firststrand,fr-secondstrand}]
                            [--rmats-novel-ss] [--no-rmats-novel-ss] [--skip-reditools]
                            [--reditools-exe REDITOOLS_EXE]
                            [--reditools-strand {auto,0,1,2}]
                            [--reditools-extra REDITOOLS_EXTRA]
                            [--reditools-post-rscript REDITOOLS_POST_RSCRIPT]
                            [--reditools-min-meanq REDITOOLS_MIN_MEANQ]
                            [--reditools-min-coverage REDITOOLS_MIN_COVERAGE]
                            [--reditools-min-frequency REDITOOLS_MIN_FREQUENCY]
                            [--run-sprint] [--sprint-exe SPRINT_EXE]
                            [--sprint-repeat-bed SPRINT_REPEAT_BED]
                            [--sprint-geta2i SPRINT_GETA2I]
                            [--sprint-strand-specific {auto,0,1}] [--bwa-exe BWA_EXE]
                            [--sprint-extra SPRINT_EXTRA] [--sprint-auto-decompress]
                            [--no-sprint-auto-decompress]
                            [--precomputed-csv-in PRECOMPUTED_CSV_IN]
                            [--precomputed-rmats-dir PRECOMPUTED_RMATS_DIR]
                            [--precomputed-redit-dir PRECOMPUTED_REDIT_DIR]
                            [--precomputed-sprint-dir PRECOMPUTED_SPRINT_DIR]
                            [--analyze-subset {inverted,hairpin,allpairs}]
                            [--window-w WINDOW_W] [--arm-aware] [--no-arm-aware]
                            [--arm-pad ARM_PAD] [--arm-min-cov ARM_MIN_COV]
                            [--min-selected-candidates MIN_SELECTED_CANDIDATES]
                            [--do-ddg] [--no-ddg] [--do-pf-interface] [--do-null-z]
                            [--null-n NULL_N] [--null-seed NULL_SEED] [--do-intarna]
                            [--cofold-strong COFOLD_STRONG]
                            [--cofold-moderate COFOLD_MODERATE]
                            [--transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT]
                            [--priority-top-n PRIORITY_TOP_N]
                            [--priority-mode {strict,relaxed}]
                            [--no-require-case-editing] [--no-require-case-ri]
                            [--priority-score-mode {expert,adaptive,balanced,supervised}]
                            [--annotation-policy {conservative,zrna_permissive}]
                            [--training-truth-table TRAINING_TRUTH_TABLE]
                            [--training-labels TRAINING_LABELS]
                            [--truth-symbol-col TRUTH_SYMBOL_COL]
                            [--truth-label-mode {positive_logfc_padj,padj_only,all_table_rows,explicit_label_col}]
                            [--truth-label-col TRUTH_LABEL_COL]
                            [--truth-padj-col TRUTH_PADJ_COL]
                            [--truth-logfc-col TRUTH_LOGFC_COL]
                            [--truth-padj-max TRUTH_PADJ_MAX]
                            [--supervised-test-size SUPERVISED_TEST_SIZE]
                            [--cv-folds CV_FOLDS]
                            [--supervised-random-state SUPERVISED_RANDOM_STATE]
                            [--supervised-model {legacy_l2,elasticnet}]
                            [--supervised-feature-panel {raw7,routes6,orientation_only,annotation_only,orientation_annotation,structure_only,condition_only,structure_condition,no_orientation_annotation,annotation_structure_condition,compact_v1,all_current,auto_prespecified}]
                            [--supervised-tune] [--no-supervised-tune]
                            [--supervised-inner-cv-folds SUPERVISED_INNER_CV_FOLDS]
                            [--supervised-selection-metric {average_precision,roc_auc,balanced_accuracy}]
                            [--supervised-c SUPERVISED_C]
                            [--supervised-l1-ratio SUPERVISED_L1_RATIO]
                            [--supervised-c-grid SUPERVISED_C_GRID]
                            [--supervised-l1-ratio-grid SUPERVISED_L1_RATIO_GRID]
                            [--zrna-score-mode {pc1,sequence_pc1,consensus}]
                            [--zrna-class-mode {quantile,fixed}]
                            [--zrna-moderate-threshold ZRNA_MODERATE_THRESHOLD]
                            [--zrna-high-threshold ZRNA_HIGH_THRESHOLD]
                            [--star-exe STAR_EXE] [--python-exe PYTHON_EXE]
                            [--rscript-exe RSCRIPT_EXE] [--bedtools-exe BEDTOOLS_EXE]
                            [--samtools-exe SAMTOOLS_EXE]
                            [--bamcoverage-exe BAMCOVERAGE_EXE]
                            [--multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE]
                            [--rnacofold-exe RNACOFOLD_EXE] [--rnafold-exe RNAFOLD_EXE]
                            [--intarna-exe INTARNA_EXE]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --samplesheet SAMPLESHEET
                        FASTQ TSV/CSV with sample_id, condition, fastq_1, fastq_2,
                        strandedness; or BAM TSV with bam_path if --input-mode bam
  --input-mode {fastq,bam}
  --fasta FASTA
  --gtf GTF
  --te-gtf TE_GTF       RepeatMasker/RMSK TE GTF; required only for --te-mode simple.
                        Advanced atena mode uses --te-genome/--te-rmsk-rds.
  --strandedness {auto,forward,reverse,unstranded,fr-firststrand,fr-secondstrand}
                        Default auto: infer after alignment with RSeQC and propagate to
                        TE, rMATS, REDItools2, and SPRINT.
  --paired              Optional override. By default, infer paired/single layout from
                        the samplesheet and input files.
  --single-end          Optional override. By default, infer paired/single layout
                        automatically.
  --read-length READ_LENGTH
                        Optional override. By default, infer the maximum observed read
                        length from FASTQ/BAM input.
  --threads THREADS
  --force               Re-run steps even when expected outputs already exist
  --quiet               Redirect noisy tool stdout/stderr to pipeline_info/logs
                        (default)
  --verbose             Print internal STAR/rMATS/REDItools/SPRINT output to terminal
  --infer-fastq-records INFER_FASTQ_RECORDS
                        FASTQ records inspected per mate/sample for layout and read-
                        length inference.
  --infer-experiment-exe INFER_EXPERIMENT_EXE
                        RSeQC strandedness inference executable.
  --strandedness-bed STRANDEDNESS_BED
                        Optional BED12 transcript annotation for RSeQC. If absent,
                        generated from --gtf.
  --strandedness-sample-size STRANDEDNESS_SAMPLE_SIZE
  --stranded-threshold STRANDED_THRESHOLD
  --unstranded-threshold UNSTRANDED_THRESHOLD
  --strandedness-fallback {unstranded,forward,reverse,error}
  --star-index STAR_INDEX
  --build-star-index    Legacy compatibility flag. A missing STAR index is now built
                        automatically.
  --sjdb-overhang SJDB_OVERHANG
                        Default: read_length - 1
  --skip-te-analysis    Skip TE analysis and reuse --precomputed-csv-in or existing
                        internal TE CSV
  --te-mode {advanced}  advanced = atena/qtex + DESeq2 + ChIPseeker (public v1.x mode)
  --te-genome TE_GENOME
                        Genome key used by the advanced atena/ChIPseeker module.
                        Standard values include hg38, mm39, and mm10. For a custom
                        assembly such as C57BL_6J_T2T_v1, use custom together with --te-
                        rmsk-rds and --te-txdb-gtf.
  --te-rmsk-rds TE_RMSK_RDS
                        Optional cached atena RepeatMasker GRanges RDS. If absent, built
                        under 02_te/rmsk_<genome>_used.rds.
  --te-force-rebuild-rmsk
  --te-use-strand       Optional override. By default, strand-aware TE counting follows
                        inferred library strandedness.
  --te-ignore-strand
  --te-yield-size TE_YIELD_SIZE
  --te-min-max-count TE_MIN_MAX_COUNT
  --te-shrink-type {ashr,none}
  --te-txdb-package TE_TXDB_PACKAGE
                        Optional packaged TxDb override, e.g.
                        TxDb.Hsapiens.UCSC.hg38.knownGene. Do not use this for a
                        custom/T2T assembly when --te-txdb-gtf is supplied.
  --te-txdb-gtf TE_TXDB_GTF
                        Gene GTF used to build a custom TxDb for ChIPseeker. Use this
                        for assemblies without a packaged TxDb, such as C57BL_6J_T2T_v1.
                        The GTF must match --fasta and --te-rmsk-rds coordinates.
  --te-txdb-rds TE_TXDB_RDS
                        Optional path for a cached custom TxDb RDS. If it exists, the R
                        module reuses it; otherwise it is built from --te-txdb-gtf and
                        saved here.
  --te-orgdb-package TE_ORGDB_PACKAGE
                        Optional OrgDb package override, e.g. org.Hs.eg.db or
                        org.Mm.eg.db. For mouse T2T, use org.Mm.eg.db.
  --te-feature-type TE_FEATURE_TYPE
                        Legacy internal fallback option; ignored by public advanced TE
                        mode
  --te-attribute TE_ATTRIBUTE
                        Legacy internal fallback option; ignored by public advanced TE
                        mode
  --te-padj-max TE_PADJ_MAX
  --te-lfc-min TE_LFC_MIN
                        For advanced mode, mirrors your old |log2FC| > 1 significant TE
                        threshold by default.
  --te-candidate-mode {strict,expressed}
                        strict: dsRNASeeker pairs are built only from
                        padj/|LFC|-significant TE loci. expressed: pairs are built from
                        observed/expressed TE loci, while strict DE status is kept as
                        evidence columns. Use expressed for RIP/dsRNA-seq validation
                        datasets.
  --te-candidate-min-mean TE_CANDIDATE_MIN_MEAN
                        For --te-candidate-mode expressed, minimum max(mean normalized
                        count in case/control) for a TE locus to enter the pair
                        universe.
  --te-candidate-padj-max TE_CANDIDATE_PADJ_MAX
                        For --te-candidate-mode expressed, optional padj cutoff for the
                        candidate universe. 1.0 keeps all expressed tested rows
                        regardless of padj.
  --te-candidate-lfc-min TE_CANDIDATE_LFC_MIN
                        For --te-candidate-mode expressed, optional abs(log2FC) cutoff
                        for the candidate universe. 0 keeps all expressed tested rows.
  --featurecounts-exe FEATURECOUNTS_EXE
                        Legacy internal fallback option; ignored by public advanced TE
                        mode
  --skip-rmats
  --rmats-exe RMATS_EXE
  --rmats-track {JC,JCEC}
  --rmats-fdr-max RMATS_FDR_MAX
  --rmats-overlap-slop RMATS_OVERLAP_SLOP
                        Pad TE-pair/arm intervals by this many bp when intersecting
                        rMATS RI events. 0 preserves exact-overlap behavior.
  --rmats-interval-mode {intron_body,event_span}
                        For RI matching, use upstreamEE→downstreamES intron body when
                        available, or full riExonStart_0base→riExonEnd event span.
  --rmats-cstat RMATS_CSTAT
  --rmats-min-intron-length RMATS_MIN_INTRON_LENGTH
                        Pass rMATS --mil. This only changes --novelSS event detection.
                        Default: 1, the most permissive positive minimum intron length.
  --rmats-max-exon-length INT|auto
                        Pass rMATS --mel (maximum EXON length, not intron length).
                        Default: auto, which scans exon records in --gtf and uses the
                        largest annotated exon length (never below the rMATS default
                        500). A positive integer may be supplied to override the
                        automatic value.
  --rmats-libtype {None,fr-unstranded,fr-firststrand,fr-secondstrand}
  --rmats-novel-ss
  --no-rmats-novel-ss
  --skip-reditools
  --reditools-exe REDITOOLS_EXE
                        REDItools2 executable/script. Default assumes
                        src/cineca/reditools.py-style arguments
  --reditools-strand {auto,0,1,2}
                        Default auto: derive REDItools2 -s from inferred library
                        orientation.
  --reditools-extra REDITOOLS_EXTRA
                        Extra raw REDItools2 arguments, quoted as one string
  --reditools-post-rscript REDITOOLS_POST_RSCRIPT
                        Optional generic R postprocessor; default uses
                        r/reditools_filter_a2i.R
  --reditools-min-meanq REDITOOLS_MIN_MEANQ
  --reditools-min-coverage REDITOOLS_MIN_COVERAGE
  --reditools-min-frequency REDITOOLS_MIN_FREQUENCY
  --run-sprint
  --sprint-exe SPRINT_EXE
  --sprint-repeat-bed SPRINT_REPEAT_BED
                        RepeatMasker/repeat BED required by SPRINT -rp
  --sprint-geta2i SPRINT_GETA2I
                        Path to SPRINT/utilities/getA2I.py
  --sprint-strand-specific {auto,0,1}
                        Default auto: 0 for inferred unstranded data, otherwise 1.
  --bwa-exe BWA_EXE
  --sprint-extra SPRINT_EXTRA
  --sprint-auto-decompress
                        Automatically materialize gzipped FASTQs for SPRINT and reuse
                        the decompressed cache.
  --no-sprint-auto-decompress
  --precomputed-csv-in PRECOMPUTED_CSV_IN
  --precomputed-rmats-dir PRECOMPUTED_RMATS_DIR
  --precomputed-redit-dir PRECOMPUTED_REDIT_DIR
  --precomputed-sprint-dir PRECOMPUTED_SPRINT_DIR
  --analyze-subset {inverted,hairpin,allpairs}
  --window-w WINDOW_W
  --arm-aware
  --no-arm-aware
  --arm-pad ARM_PAD
  --arm-min-cov ARM_MIN_COV
  --min-selected-candidates MIN_SELECTED_CANDIDATES
  --do-ddg
  --no-ddg
  --do-pf-interface
  --do-null-z
  --null-n NULL_N
  --null-seed NULL_SEED
  --do-intarna
  --cofold-strong COFOLD_STRONG
  --cofold-moderate COFOLD_MODERATE
  --transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT
  --priority-top-n PRIORITY_TOP_N
  --priority-mode {strict,relaxed}
  --no-require-case-editing
  --no-require-case-ri
  --priority-score-mode {expert,adaptive,balanced,supervised}
  --annotation-policy {conservative,zrna_permissive}
  --training-truth-table TRAINING_TRUTH_TABLE
  --training-labels TRAINING_LABELS
  --truth-symbol-col TRUTH_SYMBOL_COL
  --truth-label-mode {positive_logfc_padj,padj_only,all_table_rows,explicit_label_col}
  --truth-label-col TRUTH_LABEL_COL
  --truth-padj-col TRUTH_PADJ_COL
  --truth-logfc-col TRUTH_LOGFC_COL
  --truth-padj-max TRUTH_PADJ_MAX
  --supervised-test-size SUPERVISED_TEST_SIZE
  --cv-folds CV_FOLDS
  --supervised-random-state SUPERVISED_RANDOM_STATE
  --supervised-model {legacy_l2,elasticnet}
  --supervised-feature-panel {raw7,routes6,orientation_only,annotation_only,orientation_annotation,structure_only,condition_only,structure_condition,no_orientation_annotation,annotation_structure_condition,compact_v1,all_current,auto_prespecified}
  --supervised-tune
  --no-supervised-tune
  --supervised-inner-cv-folds SUPERVISED_INNER_CV_FOLDS
  --supervised-selection-metric {average_precision,roc_auc,balanced_accuracy}
  --supervised-c SUPERVISED_C
  --supervised-l1-ratio SUPERVISED_L1_RATIO
  --supervised-c-grid SUPERVISED_C_GRID
  --supervised-l1-ratio-grid SUPERVISED_L1_RATIO_GRID
  --zrna-score-mode {pc1,sequence_pc1,consensus}
  --zrna-class-mode {quantile,fixed}
  --zrna-moderate-threshold ZRNA_MODERATE_THRESHOLD
  --zrna-high-threshold ZRNA_HIGH_THRESHOLD
  --star-exe STAR_EXE
  --python-exe PYTHON_EXE
  --rscript-exe RSCRIPT_EXE
  --bedtools-exe BEDTOOLS_EXE
  --samtools-exe SAMTOOLS_EXE
  --bamcoverage-exe BAMCOVERAGE_EXE
  --multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE
  --rnacofold-exe RNACOFOLD_EXE
  --rnafold-exe RNAFOLD_EXE
  --intarna-exe INTARNA_EXE
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --samplesheet | string | required | FASTQ TSV/CSV with sample_id, condition, fastq_1, fastq_2, strandedness; or BAM TSV with bam_path if --input-mode bam |
| --input-mode | fastq, bam | fastq | Select reads for alignment or prealigned BAM files. |
| --fasta | string | required | Path to the reference genome FASTA matching the annotation. |
| --gtf | string | required | Path to the gene annotation in GTF format for the selected assembly. |
| --te-gtf | string | unset | RepeatMasker/RMSK TE GTF; required only for --te-mode simple. Advanced atena mode uses --te-genome/--te-rmsk-rds. |
| --strandedness | auto, forward, reverse, unstranded, fr-firststrand, fr-secondstrand | auto | Default auto: infer after alignment with RSeQC and propagate to TE, rMATS, REDItools2, and SPRINT. |
| --paired | sets True | unset | Optional override. By default, infer paired/single layout from the samplesheet and input files. |
| --single-end | sets False | unset | Optional override. By default, infer paired/single layout automatically. |
| --read-length | int | unset | Optional override. By default, infer the maximum observed read length from FASTQ/BAM input. |
| --threads | int | 16 | CPU threads passed to supported workflow stages. |
| --force | sets True | False | Re-run steps even when expected outputs already exist |
| --quiet | sets True | True | Redirect noisy tool stdout/stderr to pipeline_info/logs (default) |
| --verbose | sets False | True | Print internal STAR/rMATS/REDItools/SPRINT output to terminal |
| --infer-fastq-records | int | 10000 | FASTQ records inspected per mate/sample for layout and read-length inference. |
| --infer-experiment-exe | string | infer_experiment.py | RSeQC strandedness inference executable. |
| --strandedness-bed | string | unset | Optional BED12 transcript annotation for RSeQC. If absent, generated from --gtf. |
| --strandedness-sample-size | int | 200000 | Sampling depth for library strandedness inference. |
| --stranded-threshold | float | 0.8 | Minimum share for the dominant strand model after normalization. |
| --unstranded-threshold | float | 0.1 | Call unstranded if the normalized strand shares differ by less than this value. |
| --strandedness-fallback | unstranded, forward, reverse, error | unstranded | Library convention to use when inference is inconclusive. |
| --star-index | string | unset | Directory for the STAR reference index. |
| --build-star-index | sets True | False | Legacy compatibility flag. A missing STAR index is now built automatically. |
| --sjdb-overhang | int | unset | Default: read_length - 1 |
| --skip-te-analysis | sets True | False | Skip TE analysis and reuse --precomputed-csv-in or existing internal TE CSV |
| --te-mode | advanced | advanced | advanced = atena/qtex + DESeq2 + ChIPseeker (public v1.x mode) |
| --te-genome | string | auto | Genome key used by the advanced atena/ChIPseeker module. Standard values include hg38, mm39, and mm10. For a custom assembly such as C57BL_6J_T2T_v1, use custom together with --te-rmsk-rds and --te-txdb-gtf. |
| --te-rmsk-rds | string | unset | Optional cached atena RepeatMasker GRanges RDS. If absent, built under 02_te/rmsk_<genome>_used.rds. |
| --te-force-rebuild-rmsk | sets True | False | Rebuild the RepeatMasker annotation for TE processing. |
| --te-use-strand | sets True | unset | Optional override. By default, strand-aware TE counting follows inferred library strandedness. |
| --te-ignore-strand | sets False | unset | Override the inferred strand convention for counting repeat loci. |
| --te-yield-size | int | 1000000 | Chunk size used when reading records for TE quantification. |
| --te-min-max-count | float | 1 | Filter low counts by the maximum count across samples. |
| --te-shrink-type | ashr, none | ashr | Method for shrinking the TE log fold change. |
| --te-txdb-package | string | unset | Optional packaged TxDb override, e.g. TxDb.Hsapiens.UCSC.hg38.knownGene. Do not use this for a custom/T2T assembly when --te-txdb-gtf is supplied. |
| --te-txdb-gtf | string | unset | Gene GTF used to build a custom TxDb for ChIPseeker. Use this for assemblies without a packaged TxDb, such as C57BL_6J_T2T_v1. The GTF must match --fasta and --te-rmsk-rds coordinates. |
| --te-txdb-rds | string | unset | Optional path for a cached custom TxDb RDS. If it exists, the R module reuses it; otherwise it is built from --te-txdb-gtf and saved here. |
| --te-orgdb-package | string | unset | Optional OrgDb package override, e.g. org.Hs.eg.db or org.Mm.eg.db. For mouse T2T, use org.Mm.eg.db. |
| --te-feature-type | string | exon | Legacy internal fallback option; ignored by public advanced TE mode |
| --te-attribute | string | gene_id | Legacy internal fallback option; ignored by public advanced TE mode |
| --te-padj-max | float | 0.1 | Upper adjusted P value threshold for the TE analysis. |
| --te-lfc-min | float | 1.0 | For advanced mode, mirrors your old \|log2FC\| > 1 significant TE threshold by default. |
| --te-candidate-mode | strict, expressed | strict | strict: dsRNASeeker pairs are built only from padj/\|LFC\|-significant TE loci. expressed: pairs are built from observed/expressed TE loci, while strict DE status is kept as evidence columns. Use expressed for RIP/dsRNA-seq validation datasets. |
| --te-candidate-min-mean | float | 10.0 | For --te-candidate-mode expressed, minimum max(mean normalized count in case/control) for a TE locus to enter the pair universe. |
| --te-candidate-padj-max | float | 1.0 | For --te-candidate-mode expressed, optional padj cutoff for the candidate universe. 1.0 keeps all expressed tested rows regardless of padj. |
| --te-candidate-lfc-min | float | 0.0 | For --te-candidate-mode expressed, optional abs(log2FC) cutoff for the candidate universe. 0 keeps all expressed tested rows. |
| --featurecounts-exe | string | featureCounts | Legacy internal fallback option; ignored by public advanced TE mode |
| --skip-rmats | sets True | False | Omit the rMATS run. |
| --rmats-exe | string | rmats.py | Executable or full path for rmats.py. |
| --rmats-track | JC, JCEC | JCEC | Select junction counts alone or junction and exon counts. |
| --rmats-fdr-max | float | 0.05 | Upper false discovery rate threshold for splice events. |
| --rmats-overlap-slop | int | 0 | Pad TE-pair/arm intervals by this many bp when intersecting rMATS RI events. 0 preserves exact-overlap behavior. |
| --rmats-interval-mode | intron_body, event_span | intron_body | For RI matching, use upstreamEE→downstreamES intron body when available, or full riExonStart_0base→riExonEnd event span. |
| --rmats-cstat | float | 0.0001 | Difference cutoff passed to rMATS for its statistical test. |
| --rmats-min-intron-length | int | 1 | Pass rMATS --mil. This only changes --novelSS event detection. Default: 1, the most permissive positive minimum intron length. |
| --rmats-max-exon-length | string | auto | Pass rMATS --mel (maximum EXON length, not intron length). Default: auto, which scans exon records in --gtf and uses the largest annotated exon length (never below the rMATS default 500). A positive integer may be supplied to override the automatic value. |
| --rmats-libtype | None, fr-unstranded, fr-firststrand, fr-secondstrand | unset | Library orientation supplied to rMATS. |
| --rmats-novel-ss | sets True | True | Enable or disable novel splice sites in rMATS. |
| --no-rmats-novel-ss | sets False | True | Enable or disable novel splice sites in rMATS. |
| --skip-reditools | sets True | False | Omit the REDItools run. |
| --reditools-exe | string | reditools.py | REDItools2 executable/script. Default assumes src/cineca/reditools.py-style arguments |
| --reditools-strand | auto, 0, 1, 2 | auto | Default auto: derive REDItools2 -s from inferred library orientation. |
| --reditools-extra | string | empty string | Extra raw REDItools2 arguments, quoted as one string |
| --reditools-post-rscript | string | unset | Optional generic R postprocessor; default uses r/reditools_filter_a2i.R |
| --reditools-min-meanq | float | 25 | Minimum mean quality threshold for editing evidence. |
| --reditools-min-coverage | float | 12 | Minimum coverage threshold for editing evidence. |
| --reditools-min-frequency | float | 0.03 | Minimum observed editing frequency. |
| --run-sprint | sets True | False | Enable the optional SPRINT editing workflow. |
| --sprint-exe | string | sprint | Executable or full path for sprint. |
| --sprint-repeat-bed | string | unset | RepeatMasker/repeat BED required by SPRINT -rp |
| --sprint-geta2i | string | unset | Path to SPRINT/utilities/getA2I.py |
| --sprint-strand-specific | auto, 0, 1 | auto | Default auto: 0 for inferred unstranded data, otherwise 1. |
| --bwa-exe | string | bwa | Executable or full path for bwa. |
| --sprint-extra | string | empty string | Additional arguments for SPRINT. |
| --sprint-auto-decompress | sets True | True | Automatically materialize gzipped FASTQs for SPRINT and reuse the decompressed cache. |
| --no-sprint-auto-decompress | sets False | True | Disable automatic FASTQ decompression for SPRINT. |
| --precomputed-csv-in | string | unset | Use an existing TE input CSV. |
| --precomputed-rmats-dir | string | unset | Directory of existing splice event results to reuse. |
| --precomputed-redit-dir | string | unset | Directory of existing REDItools results to reuse. |
| --precomputed-sprint-dir | string | unset | Directory of existing SPRINT editing calls to reuse. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --window-w | int | 1000 | Genomic pair search radius in base pairs. |
| --arm-aware | sets True | True | Enable or disable per-arm coverage summaries. |
| --no-arm-aware | sets False | True | Enable or disable per-arm coverage summaries. |
| --arm-pad | int | 100 | Padding around a repeat arm in base pairs for coverage analysis. |
| --arm-min-cov | float | 0.0 | Each arm must exceed this threshold for the both-arms coverage flag. |
| --min-selected-candidates | int | 2 | Stop before the coverage summary if fewer intervals are selected. |
| --do-ddg | sets True | True | Enable or disable the duplex free energy difference calculation. |
| --no-ddg | sets False | True | Enable or disable the duplex free energy difference calculation. |
| --do-pf-interface | sets True | False | Calculate partition function support for the pairing interface. |
| --do-null-z | sets True | False | Compute the shuffled sequence null comparison. |
| --null-n | int | 50 | Number of shuffles for the null comparison when enabled. |
| --null-seed | int | 1 | Random seed for the null comparison. |
| --do-intarna | sets True | False | Run IntaRNA for interaction evidence. |
| --cofold-strong | float | -30 | Energy cutoff for the strong cofold category. |
| --cofold-moderate | float | -15 | Energy cutoff for the moderate cofold category. |
| --transcript-mapping-rscript | string | r/map_te_transcript_strands_from_gtf.R | Path to the script that maps repeat loci to transcript strands. |
| --priority-top-n | int | 20 | Number of strict high-priority candidates to export separately. |
| --priority-mode | strict, relaxed | strict | strict requires case editing and case RI; relaxed keeps gates but labels incomplete candidates. |
| --no-require-case-editing | sets False | True | Do not require case-enriched SPRINT/REDI editing for strict priority_gate_pass. |
| --no-require-case-ri | sets False | True | Do not require case-high rMATS RI for strict priority_gate_pass. |
| --priority-score-mode | expert, adaptive, balanced, supervised | adaptive | adaptive uses gate-derived ADPS weights; balanced uses equal weights across non-gate evidence blocks; supervised uses label-driven logistic ranking. |
| --annotation-policy | conservative, zrna_permissive | conservative | zrna_permissive differs only by allowing known 3UTR-3UTR pairs; unknown annotations remain rejected. |
| --training-truth-table | string | unset | Gene-level truth table used to derive pair labels by matching truth symbols to A_SYMBOL/B_SYMBOL. |
| --training-labels | string | unset | Optional precomputed pair-level labels file with columns pair_id and label. |
| --truth-symbol-col | string | Symbol | Gene-symbol column in --training-truth-table. |
| --truth-label-mode | positive_logfc_padj, padj_only, all_table_rows, explicit_label_col | positive_logfc_padj | How positives are defined from --training-truth-table. |
| --truth-label-col | string | unset | 0/1 label column used when --truth-label-mode explicit_label_col. |
| --truth-padj-col | string | padj | Adjusted-P/FDR column used by positive_logfc_padj or padj_only modes. |
| --truth-logfc-col | string | log2FoldChange | Log2 fold-change column used by positive_logfc_padj mode. |
| --truth-padj-max | float | 0.05 | Adjusted-P/FDR threshold used by positive_logfc_padj or padj_only modes. |
| --supervised-test-size | float | 0.25 | Held-out test fraction for supervised diagnostics. Use 0 to disable held-out testing. |
| --cv-folds | int | 5 | Number of stratified CV folds for supervised diagnostics. Use 0 to disable CV. |
| --supervised-random-state | int | 1 | Random seed for supervised train/test and cross-validation splits. |
| --supervised-model | legacy_l2, elasticnet | legacy_l2 | legacy_l2 is a fixed L2 comparator; elasticnet permits L2/L1/Elastic-Net selection, using LBFGS for l1_ratio=0 and SAGA otherwise. |
| --supervised-feature-panel | raw7, routes6, orientation_only, annotation_only, orientation_annotation, structure_only, condition_only, structure_condition, no_orientation_annotation, annotation_structure_condition, compact_v1, all_current, auto_prespecified | raw7 | Use raw7 evidence components, routes6 pre-specified composites, a backward-compatible panel, or select raw7 versus routes6 inside grouped training CV. |
| --supervised-tune | sets True | False | Tune regularization, and panel when auto_prespecified, using grouped CV within the training matrix only. |
| --no-supervised-tune | sets False | False | Use fixed supervised model settings. |
| --supervised-inner-cv-folds | int | 3 | Inner folds used for supervised model selection. |
| --supervised-selection-metric | average_precision, roc_auc, balanced_accuracy | average_precision | Metric to optimize during supervised model selection. |
| --supervised-c | float | 1.0 | Fixed inverse regularization strength when --supervised-tune is not used. |
| --supervised-l1-ratio | float | 0.5 | Fixed elastic-net L1 ratio when --supervised-tune is not used. |
| --supervised-c-grid | string | 0.03,0.3,3 | Comma-separated inverse regularization strengths for tuning. |
| --supervised-l1-ratio-grid | string | 0,0.5,1 | Comma-separated elastic net L1 mixing fractions for tuning. |
| --zrna-score-mode | pc1, sequence_pc1, consensus | pc1 | Choose the evidence combination for the Z-RNA propensity score. |
| --zrna-class-mode | quantile, fixed | quantile | Interpret class cutoffs as quantiles or fixed thresholds. |
| --zrna-moderate-threshold | float | 0.33 | Boundary for the moderate Z-RNA propensity category. |
| --zrna-high-threshold | float | 0.67 | Boundary for the high Z-RNA propensity category. |
| --star-exe | string | STAR | Executable or full path for STAR. |
| --python-exe | string | python3 | Executable or full path for python3. |
| --rscript-exe | string | Rscript | Executable or full path for Rscript. |
| --bedtools-exe | string | bedtools | Executable or full path for bedtools. |
| --samtools-exe | string | samtools | Executable or full path for samtools. |
| --bamcoverage-exe | string | bamCoverage | Executable or full path for bamCoverage. |
| --multibigwigsummary-exe | string | multiBigwigSummary | Executable or full path for multiBigwigSummary. |
| --rnacofold-exe | string | RNAcofold | Executable or full path for RNAcofold. |
| --rnafold-exe | string | RNAfold | Executable or full path for RNAfold. |
| --intarna-exe | string | IntaRNA | Executable or full path for IntaRNA. |

## run

```text
usage: dsRNASeeker run [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                       --control-label CONTROL_LABEL --condition CONDITION --samplesheet
                       SAMPLESHEET --csv-in CSV_IN --fasta FASTA --gtf GTF
                       [--sprint-a2i-dir SPRINT_A2I_DIR] [--redit-dirs [REDIT_DIRS ...]]
                       [--analyze-subset {inverted,hairpin,allpairs}]
                       [--window-w WINDOW_W] [--arm-aware] [--no-arm-aware]
                       [--arm-pad ARM_PAD] [--arm-min-cov ARM_MIN_COV] [--do-ddg]
                       [--no-ddg] [--do-pf-interface] [--do-null-z] [--null-n NULL_N]
                       [--null-seed NULL_SEED] [--do-intarna]
                       [--cofold-strong COFOLD_STRONG]
                       [--cofold-moderate COFOLD_MODERATE]
                       [--transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT]
                       [--python-exe PYTHON_EXE] [--rscript-exe RSCRIPT_EXE]
                       [--bedtools-exe BEDTOOLS_EXE] [--samtools-exe SAMTOOLS_EXE]
                       [--bamcoverage-exe BAMCOVERAGE_EXE]
                       [--multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE]
                       [--rnacofold-exe RNACOFOLD_EXE] [--rnafold-exe RNAFOLD_EXE]
                       [--intarna-exe INTARNA_EXE]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --condition CONDITION
  --samplesheet SAMPLESHEET
                        TSV with columns: sample_id, condition, bam_path
  --csv-in CSV_IN
  --fasta FASTA
  --gtf GTF
  --sprint-a2i-dir SPRINT_A2I_DIR
  --redit-dirs [REDIT_DIRS ...]
  --analyze-subset {inverted,hairpin,allpairs}
  --window-w WINDOW_W
  --arm-aware
  --no-arm-aware
  --arm-pad ARM_PAD
  --arm-min-cov ARM_MIN_COV
  --do-ddg
  --no-ddg
  --do-pf-interface
  --do-null-z
  --null-n NULL_N
  --null-seed NULL_SEED
  --do-intarna
  --cofold-strong COFOLD_STRONG
  --cofold-moderate COFOLD_MODERATE
  --transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT
  --python-exe PYTHON_EXE
  --rscript-exe RSCRIPT_EXE
  --bedtools-exe BEDTOOLS_EXE
  --samtools-exe SAMTOOLS_EXE
  --bamcoverage-exe BAMCOVERAGE_EXE
  --multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE
  --rnacofold-exe RNACOFOLD_EXE
  --rnafold-exe RNAFOLD_EXE
  --intarna-exe INTARNA_EXE
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --condition | string | required | Condition to process in this invocation. |
| --samplesheet | string | required | TSV with columns: sample_id, condition, bam_path |
| --csv-in | string | required | Input CSV of repeat loci for candidate generation. |
| --fasta | string | required | Path to the reference genome FASTA matching the annotation. |
| --gtf | string | required | Path to the gene annotation in GTF format for the selected assembly. |
| --sprint-a2i-dir | string | unset | Directory of SPRINT A-to-I calls. |
| --redit-dirs | string | [] | Directories containing REDItools evidence. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --window-w | int | 1000 | Genomic pair search radius in base pairs. |
| --arm-aware | sets True | True | Enable or disable per-arm coverage summaries. |
| --no-arm-aware | sets False | True | Enable or disable per-arm coverage summaries. |
| --arm-pad | int | 100 | Padding around a repeat arm in base pairs for coverage analysis. |
| --arm-min-cov | float | 0.0 | Each arm must exceed this threshold for the both-arms coverage flag. |
| --do-ddg | sets True | True | Enable or disable the duplex free energy difference calculation. |
| --no-ddg | sets False | True | Enable or disable the duplex free energy difference calculation. |
| --do-pf-interface | sets True | False | Calculate partition function support for the pairing interface. |
| --do-null-z | sets True | False | Compute the shuffled sequence null comparison. |
| --null-n | int | 50 | Number of shuffles for the null comparison when enabled. |
| --null-seed | int | 1 | Random seed for the null comparison. |
| --do-intarna | sets True | False | Run IntaRNA for interaction evidence. |
| --cofold-strong | float | -30 | Energy cutoff for the strong cofold category. |
| --cofold-moderate | float | -15 | Energy cutoff for the moderate cofold category. |
| --transcript-mapping-rscript | string | r/map_te_transcript_strands_from_gtf.R | Path to the script that maps repeat loci to transcript strands. |
| --python-exe | string | python3 | Executable or full path for python3. |
| --rscript-exe | string | Rscript | Executable or full path for Rscript. |
| --bedtools-exe | string | bedtools | Executable or full path for bedtools. |
| --samtools-exe | string | samtools | Executable or full path for samtools. |
| --bamcoverage-exe | string | bamCoverage | Executable or full path for bamCoverage. |
| --multibigwigsummary-exe | string | multiBigwigSummary | Executable or full path for multiBigwigSummary. |
| --rnacofold-exe | string | RNAcofold | Executable or full path for RNAcofold. |
| --rnafold-exe | string | RNAfold | Executable or full path for RNAfold. |
| --intarna-exe | string | IntaRNA | Executable or full path for IntaRNA. |

## summary

```text
usage: dsRNASeeker summary [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                           --control-label CONTROL_LABEL --csv-in CSV_IN
                           [--analyze-subset {inverted,hairpin,allpairs}]
                           [--rmats-dir RMATS_DIR] [--rmats-track {JC,JCEC}]
                           [--rmats-fdr-max RMATS_FDR_MAX]
                           [--rmats-overlap-slop RMATS_OVERLAP_SLOP]
                           [--rmats-interval-mode {intron_body,event_span}]
                           [--rmats-group1-label RMATS_GROUP1_LABEL]
                           [--rmats-group2-label RMATS_GROUP2_LABEL] [--rmats-flip-dpsi]
                           [--bedtools-exe BEDTOOLS_EXE]
                           [--priority-top-n PRIORITY_TOP_N]
                           [--priority-mode {strict,relaxed}]
                           [--no-require-case-editing] [--no-require-case-ri]
                           [--priority-score-mode {expert,adaptive,balanced,supervised}]
                           [--annotation-policy {conservative,zrna_permissive}]
                           [--training-truth-table TRAINING_TRUTH_TABLE]
                           [--training-labels TRAINING_LABELS]
                           [--truth-symbol-col TRUTH_SYMBOL_COL]
                           [--truth-label-mode {positive_logfc_padj,padj_only,all_table_rows,explicit_label_col}]
                           [--truth-label-col TRUTH_LABEL_COL]
                           [--truth-padj-col TRUTH_PADJ_COL]
                           [--truth-logfc-col TRUTH_LOGFC_COL]
                           [--truth-padj-max TRUTH_PADJ_MAX]
                           [--supervised-test-size SUPERVISED_TEST_SIZE]
                           [--cv-folds CV_FOLDS]
                           [--supervised-random-state SUPERVISED_RANDOM_STATE]
                           [--supervised-model {legacy_l2,elasticnet}]
                           [--supervised-feature-panel {raw7,routes6,orientation_only,annotation_only,orientation_annotation,structure_only,condition_only,structure_condition,no_orientation_annotation,annotation_structure_condition,compact_v1,all_current,auto_prespecified}]
                           [--supervised-tune] [--no-supervised-tune]
                           [--supervised-inner-cv-folds SUPERVISED_INNER_CV_FOLDS]
                           [--supervised-selection-metric {average_precision,roc_auc,balanced_accuracy}]
                           [--supervised-c SUPERVISED_C]
                           [--supervised-l1-ratio SUPERVISED_L1_RATIO]
                           [--supervised-c-grid SUPERVISED_C_GRID]
                           [--supervised-l1-ratio-grid SUPERVISED_L1_RATIO_GRID]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --csv-in CSV_IN
  --analyze-subset {inverted,hairpin,allpairs}
  --rmats-dir RMATS_DIR
  --rmats-track {JC,JCEC}
  --rmats-fdr-max RMATS_FDR_MAX
  --rmats-overlap-slop RMATS_OVERLAP_SLOP
                        Pad TE-pair/arm intervals by this many bp when intersecting
                        rMATS RI events. 0 preserves exact-overlap behavior.
  --rmats-interval-mode {intron_body,event_span}
                        For RI matching, use upstreamEE→downstreamES intron body when
                        available, or full riExonStart_0base→riExonEnd event span.
  --rmats-group1-label RMATS_GROUP1_LABEL
  --rmats-group2-label RMATS_GROUP2_LABEL
  --rmats-flip-dpsi     Flip rMATS IncLevelDifference sign before RI direction calls.
                        Use when rMATS was run as control-minus-case but summary should
                        report case-minus-control.
  --bedtools-exe BEDTOOLS_EXE
  --priority-top-n PRIORITY_TOP_N
                        Number of strict high-priority candidates to export separately.
  --priority-mode {strict,relaxed}
                        strict requires case editing and case RI; relaxed keeps gates
                        but labels incomplete candidates.
  --no-require-case-editing
                        Do not require case-enriched SPRINT/REDI editing for strict
                        priority_gate_pass.
  --no-require-case-ri  Do not require case-high rMATS RI for strict priority_gate_pass.
  --priority-score-mode {expert,adaptive,balanced,supervised}
                        adaptive uses gate-derived ADPS weights; balanced uses equal
                        weights across non-gate evidence blocks; supervised uses label-
                        driven logistic ranking.
  --annotation-policy {conservative,zrna_permissive}
                        zrna_permissive differs only by allowing known 3UTR-3UTR pairs;
                        unknown annotations remain rejected.
  --training-truth-table TRAINING_TRUTH_TABLE
                        Gene-level truth table used to derive pair labels by matching
                        truth symbols to A_SYMBOL/B_SYMBOL.
  --training-labels TRAINING_LABELS
                        Optional precomputed pair-level labels file with columns pair_id
                        and label.
  --truth-symbol-col TRUTH_SYMBOL_COL
                        Gene-symbol column in --training-truth-table.
  --truth-label-mode {positive_logfc_padj,padj_only,all_table_rows,explicit_label_col}
                        How positives are defined from --training-truth-table.
  --truth-label-col TRUTH_LABEL_COL
                        0/1 label column used when --truth-label-mode
                        explicit_label_col.
  --truth-padj-col TRUTH_PADJ_COL
                        Adjusted-P/FDR column used by positive_logfc_padj or padj_only
                        modes.
  --truth-logfc-col TRUTH_LOGFC_COL
                        Log2 fold-change column used by positive_logfc_padj mode.
  --truth-padj-max TRUTH_PADJ_MAX
                        Adjusted-P/FDR threshold used by positive_logfc_padj or
                        padj_only modes.
  --supervised-test-size SUPERVISED_TEST_SIZE
                        Held-out test fraction for supervised diagnostics. Use 0 to
                        disable held-out testing.
  --cv-folds CV_FOLDS   Number of stratified CV folds for supervised diagnostics. Use 0
                        to disable CV.
  --supervised-random-state SUPERVISED_RANDOM_STATE
                        Random seed for supervised train/test and cross-validation
                        splits.
  --supervised-model {legacy_l2,elasticnet}
                        legacy_l2 is a fixed L2 comparator; elasticnet permits
                        L2/L1/Elastic-Net selection, using LBFGS for l1_ratio=0 and SAGA
                        otherwise.
  --supervised-feature-panel {raw7,routes6,orientation_only,annotation_only,orientation_annotation,structure_only,condition_only,structure_condition,no_orientation_annotation,annotation_structure_condition,compact_v1,all_current,auto_prespecified}
                        Use raw7 evidence components, routes6 pre-specified composites,
                        a backward-compatible panel, or select raw7 versus routes6
                        inside grouped training CV.
  --supervised-tune     Tune regularization, and panel when auto_prespecified, using
                        grouped CV within the training matrix only.
  --no-supervised-tune
  --supervised-inner-cv-folds SUPERVISED_INNER_CV_FOLDS
  --supervised-selection-metric {average_precision,roc_auc,balanced_accuracy}
  --supervised-c SUPERVISED_C
                        Fixed inverse regularization strength when --supervised-tune is
                        not used.
  --supervised-l1-ratio SUPERVISED_L1_RATIO
                        Fixed elastic-net L1 ratio when --supervised-tune is not used.
  --supervised-c-grid SUPERVISED_C_GRID
  --supervised-l1-ratio-grid SUPERVISED_L1_RATIO_GRID
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --csv-in | string | required | Input CSV of repeat loci for candidate generation. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --rmats-dir | string | unset | Directory containing rMATS event results. |
| --rmats-track | JC, JCEC | JCEC | Select junction counts alone or junction and exon counts. |
| --rmats-fdr-max | float | 0.05 | Upper false discovery rate threshold for splice events. |
| --rmats-overlap-slop | int | 0 | Pad TE-pair/arm intervals by this many bp when intersecting rMATS RI events. 0 preserves exact-overlap behavior. |
| --rmats-interval-mode | intron_body, event_span | intron_body | For RI matching, use upstreamEE→downstreamES intron body when available, or full riExonStart_0base→riExonEnd event span. |
| --rmats-group1-label | string | unset | Identify the first rMATS group to interpret the direction of the difference. |
| --rmats-group2-label | string | unset | Identify the second rMATS group to interpret the direction of the difference. |
| --rmats-flip-dpsi | sets True | False | Flip rMATS IncLevelDifference sign before RI direction calls. Use when rMATS was run as control-minus-case but summary should report case-minus-control. |
| --bedtools-exe | string | bedtools | Executable or full path for bedtools. |
| --priority-top-n | int | 20 | Number of strict high-priority candidates to export separately. |
| --priority-mode | strict, relaxed | strict | strict requires case editing and case RI; relaxed keeps gates but labels incomplete candidates. |
| --no-require-case-editing | sets False | True | Do not require case-enriched SPRINT/REDI editing for strict priority_gate_pass. |
| --no-require-case-ri | sets False | True | Do not require case-high rMATS RI for strict priority_gate_pass. |
| --priority-score-mode | expert, adaptive, balanced, supervised | adaptive | adaptive uses gate-derived ADPS weights; balanced uses equal weights across non-gate evidence blocks; supervised uses label-driven logistic ranking. |
| --annotation-policy | conservative, zrna_permissive | conservative | zrna_permissive differs only by allowing known 3UTR-3UTR pairs; unknown annotations remain rejected. |
| --training-truth-table | string | unset | Gene-level truth table used to derive pair labels by matching truth symbols to A_SYMBOL/B_SYMBOL. |
| --training-labels | string | unset | Optional precomputed pair-level labels file with columns pair_id and label. |
| --truth-symbol-col | string | Symbol | Gene-symbol column in --training-truth-table. |
| --truth-label-mode | positive_logfc_padj, padj_only, all_table_rows, explicit_label_col | positive_logfc_padj | How positives are defined from --training-truth-table. |
| --truth-label-col | string | unset | 0/1 label column used when --truth-label-mode explicit_label_col. |
| --truth-padj-col | string | padj | Adjusted-P/FDR column used by positive_logfc_padj or padj_only modes. |
| --truth-logfc-col | string | log2FoldChange | Log2 fold-change column used by positive_logfc_padj mode. |
| --truth-padj-max | float | 0.05 | Adjusted-P/FDR threshold used by positive_logfc_padj or padj_only modes. |
| --supervised-test-size | float | 0.25 | Held-out test fraction for supervised diagnostics. Use 0 to disable held-out testing. |
| --cv-folds | int | 5 | Number of stratified CV folds for supervised diagnostics. Use 0 to disable CV. |
| --supervised-random-state | int | 1 | Random seed for supervised train/test and cross-validation splits. |
| --supervised-model | legacy_l2, elasticnet | legacy_l2 | legacy_l2 is a fixed L2 comparator; elasticnet permits L2/L1/Elastic-Net selection, using LBFGS for l1_ratio=0 and SAGA otherwise. |
| --supervised-feature-panel | raw7, routes6, orientation_only, annotation_only, orientation_annotation, structure_only, condition_only, structure_condition, no_orientation_annotation, annotation_structure_condition, compact_v1, all_current, auto_prespecified | raw7 | Use raw7 evidence components, routes6 pre-specified composites, a backward-compatible panel, or select raw7 versus routes6 inside grouped training CV. |
| --supervised-tune | sets True | False | Tune regularization, and panel when auto_prespecified, using grouped CV within the training matrix only. |
| --no-supervised-tune | sets False | False | Use fixed supervised model settings. |
| --supervised-inner-cv-folds | int | 3 | Inner folds used for supervised model selection. |
| --supervised-selection-metric | average_precision, roc_auc, balanced_accuracy | average_precision | Metric to optimize during supervised model selection. |
| --supervised-c | float | 1.0 | Fixed inverse regularization strength when --supervised-tune is not used. |
| --supervised-l1-ratio | float | 0.5 | Fixed elastic-net L1 ratio when --supervised-tune is not used. |
| --supervised-c-grid | string | 0.03,0.3,3 | Comma-separated inverse regularization strengths for tuning. |
| --supervised-l1-ratio-grid | string | 0,0.5,1 | Comma-separated elastic net L1 mixing fractions for tuning. |

## delta

```text
usage: dsRNASeeker delta [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                         --control-label CONTROL_LABEL
                         [--analyze-subset {inverted,hairpin,allpairs}]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --analyze-subset {inverted,hairpin,allpairs}
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |

## check

```text
usage: dsRNASeeker check [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                         --control-label CONTROL_LABEL --condition CONDITION
                         --samplesheet SAMPLESHEET --csv-in CSV_IN --fasta FASTA --gtf
                         GTF [--sprint-a2i-dir SPRINT_A2I_DIR]
                         [--redit-dirs [REDIT_DIRS ...]]
                         [--analyze-subset {inverted,hairpin,allpairs}]
                         [--window-w WINDOW_W] [--arm-aware] [--no-arm-aware]
                         [--arm-pad ARM_PAD] [--arm-min-cov ARM_MIN_COV] [--do-ddg]
                         [--no-ddg] [--do-pf-interface] [--do-null-z] [--null-n NULL_N]
                         [--null-seed NULL_SEED] [--do-intarna]
                         [--cofold-strong COFOLD_STRONG]
                         [--cofold-moderate COFOLD_MODERATE]
                         [--transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT]
                         [--python-exe PYTHON_EXE] [--rscript-exe RSCRIPT_EXE]
                         [--bedtools-exe BEDTOOLS_EXE] [--samtools-exe SAMTOOLS_EXE]
                         [--bamcoverage-exe BAMCOVERAGE_EXE]
                         [--multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE]
                         [--rnacofold-exe RNACOFOLD_EXE] [--rnafold-exe RNAFOLD_EXE]
                         [--intarna-exe INTARNA_EXE]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --condition CONDITION
  --samplesheet SAMPLESHEET
                        TSV with columns: sample_id, condition, bam_path
  --csv-in CSV_IN
  --fasta FASTA
  --gtf GTF
  --sprint-a2i-dir SPRINT_A2I_DIR
  --redit-dirs [REDIT_DIRS ...]
  --analyze-subset {inverted,hairpin,allpairs}
  --window-w WINDOW_W
  --arm-aware
  --no-arm-aware
  --arm-pad ARM_PAD
  --arm-min-cov ARM_MIN_COV
  --do-ddg
  --no-ddg
  --do-pf-interface
  --do-null-z
  --null-n NULL_N
  --null-seed NULL_SEED
  --do-intarna
  --cofold-strong COFOLD_STRONG
  --cofold-moderate COFOLD_MODERATE
  --transcript-mapping-rscript TRANSCRIPT_MAPPING_RSCRIPT
  --python-exe PYTHON_EXE
  --rscript-exe RSCRIPT_EXE
  --bedtools-exe BEDTOOLS_EXE
  --samtools-exe SAMTOOLS_EXE
  --bamcoverage-exe BAMCOVERAGE_EXE
  --multibigwigsummary-exe MULTIBIGWIGSUMMARY_EXE
  --rnacofold-exe RNACOFOLD_EXE
  --rnafold-exe RNAFOLD_EXE
  --intarna-exe INTARNA_EXE
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --condition | string | required | Condition to process in this invocation. |
| --samplesheet | string | required | TSV with columns: sample_id, condition, bam_path |
| --csv-in | string | required | Input CSV of repeat loci for candidate generation. |
| --fasta | string | required | Path to the reference genome FASTA matching the annotation. |
| --gtf | string | required | Path to the gene annotation in GTF format for the selected assembly. |
| --sprint-a2i-dir | string | unset | Directory of SPRINT A-to-I calls. |
| --redit-dirs | string | [] | Directories containing REDItools evidence. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --window-w | int | 1000 | Genomic pair search radius in base pairs. |
| --arm-aware | sets True | True | Enable or disable per-arm coverage summaries. |
| --no-arm-aware | sets False | True | Enable or disable per-arm coverage summaries. |
| --arm-pad | int | 100 | Padding around a repeat arm in base pairs for coverage analysis. |
| --arm-min-cov | float | 0.0 | Each arm must exceed this threshold for the both-arms coverage flag. |
| --do-ddg | sets True | True | Enable or disable the duplex free energy difference calculation. |
| --no-ddg | sets False | True | Enable or disable the duplex free energy difference calculation. |
| --do-pf-interface | sets True | False | Calculate partition function support for the pairing interface. |
| --do-null-z | sets True | False | Compute the shuffled sequence null comparison. |
| --null-n | int | 50 | Number of shuffles for the null comparison when enabled. |
| --null-seed | int | 1 | Random seed for the null comparison. |
| --do-intarna | sets True | False | Run IntaRNA for interaction evidence. |
| --cofold-strong | float | -30 | Energy cutoff for the strong cofold category. |
| --cofold-moderate | float | -15 | Energy cutoff for the moderate cofold category. |
| --transcript-mapping-rscript | string | r/map_te_transcript_strands_from_gtf.R | Path to the script that maps repeat loci to transcript strands. |
| --python-exe | string | python3 | Executable or full path for python3. |
| --rscript-exe | string | Rscript | Executable or full path for Rscript. |
| --bedtools-exe | string | bedtools | Executable or full path for bedtools. |
| --samtools-exe | string | samtools | Executable or full path for samtools. |
| --bamcoverage-exe | string | bamCoverage | Executable or full path for bamCoverage. |
| --multibigwigsummary-exe | string | multiBigwigSummary | Executable or full path for multiBigwigSummary. |
| --rnacofold-exe | string | RNAcofold | Executable or full path for RNAcofold. |
| --rnafold-exe | string | RNAfold | Executable or full path for RNAfold. |
| --intarna-exe | string | IntaRNA | Executable or full path for IntaRNA. |

## zrna

```text
usage: dsRNASeeker zrna [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                        --control-label CONTROL_LABEL
                        [--analyze-subset {inverted,hairpin,allpairs}]
                        [--summary-in SUMMARY_IN] [--case-fasta CASE_FASTA]
                        [--control-fasta CONTROL_FASTA]
                        [--zrna-score-mode {pc1,sequence_pc1,consensus}]
                        [--zrna-class-mode {quantile,fixed}]
                        [--zrna-moderate-threshold ZRNA_MODERATE_THRESHOLD]
                        [--zrna-high-threshold ZRNA_HIGH_THRESHOLD]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --analyze-subset {inverted,hairpin,allpairs}
  --summary-in SUMMARY_IN
  --case-fasta CASE_FASTA
  --control-fasta CONTROL_FASTA
  --zrna-score-mode {pc1,sequence_pc1,consensus}
  --zrna-class-mode {quantile,fixed}
  --zrna-moderate-threshold ZRNA_MODERATE_THRESHOLD
  --zrna-high-threshold ZRNA_HIGH_THRESHOLD
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --summary-in | string | unset | Existing TEpair_dsRNA_master.summary.with_RI.csv. No upstream stages are rerun. |
| --case-fasta | string | unset | Sequence FASTA for the case condition. |
| --control-fasta | string | unset | Sequence FASTA for the control condition. |
| --zrna-score-mode | pc1, sequence_pc1, consensus | pc1 | Choose the evidence combination for the Z-RNA propensity score. |
| --zrna-class-mode | quantile, fixed | quantile | Interpret class cutoffs as quantiles or fixed thresholds. |
| --zrna-moderate-threshold | float | 0.33 | Boundary for the moderate Z-RNA propensity category. |
| --zrna-high-threshold | float | 0.67 | Boundary for the high Z-RNA propensity category. |

## molecule-model

```text
usage: dsRNASeeker molecule-model [-h] --output-dir OUTPUT_DIR --case-label CASE_LABEL
                                  --control-label CONTROL_LABEL --gtf GTF
                                  [--analyze-subset {inverted,hairpin,allpairs}]
                                  [--summary-in SUMMARY_IN]
                                  [--zrna-summary ZRNA_SUMMARY] [--include-default-zrna]
                                  [--no-include-default-zrna]
                                  [--transcript-overlap-fraction TRANSCRIPT_OVERLAP_FRACTION]
                                  [--transcript-containment-slop TRANSCRIPT_CONTAINMENT_SLOP]
                                  [--max-transcript-ids MAX_TRANSCRIPT_IDS]

options:
  -h, --help            show this help message and exit
  --output-dir OUTPUT_DIR
  --case-label CASE_LABEL
  --control-label CONTROL_LABEL
  --gtf GTF
  --analyze-subset {inverted,hairpin,allpairs}
  --summary-in SUMMARY_IN
  --zrna-summary ZRNA_SUMMARY
  --include-default-zrna
  --no-include-default-zrna
  --transcript-overlap-fraction TRANSCRIPT_OVERLAP_FRACTION
  --transcript-containment-slop TRANSCRIPT_CONTAINMENT_SLOP
  --max-transcript-ids MAX_TRANSCRIPT_IDS
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --output-dir | string | required | Destination for the command outputs. |
| --case-label | string | required | Name of the case condition in the sample sheet. |
| --control-label | string | required | Name of the reference condition in the sample sheet. |
| --gtf | string | required | Path to the gene annotation in GTF format for the selected assembly. |
| --analyze-subset | inverted, hairpin, allpairs | inverted | Select the pair subset for analysis. |
| --summary-in | string | unset | Existing TEpair_dsRNA_master.summary.with_RI.csv. No upstream stages are rerun. |
| --zrna-summary | string | unset | Path to the Z-RNA summary to join to the candidates. |
| --include-default-zrna | sets True | True | Enable or disable automatic inclusion of the default Z-RNA summary. |
| --no-include-default-zrna | sets False | True | Enable or disable automatic inclusion of the default Z-RNA summary. |
| --transcript-overlap-fraction | float | 0.8 | Fraction of overlap required for transcript compatibility. |
| --transcript-containment-slop | int | 0 | Allowable boundary tolerance in base pairs for transcript containment. |
| --max-transcript-ids | int | 20 | Limit the transcript identifiers reported per result. |

## supervised-benchmark

```text
usage: dsRNASeeker supervised-benchmark [-h] --manifest MANIFEST
                                        [--input-root INPUT_ROOT] --output-dir
                                        OUTPUT_DIR [--outer-folds OUTER_FOLDS]
                                        [--inner-folds INNER_FOLDS]
                                        [--selection-metric {average_precision,roc_auc,balanced_accuracy}]
                                        [--c-grid C_GRID]
                                        [--l1-ratio-grid L1_RATIO_GRID]
                                        [--same-study-min-positive SAME_STUDY_MIN_POSITIVE]
                                        [--same-study-min-negative SAME_STUDY_MIN_NEGATIVE]
                                        [--bootstrap BOOTSTRAP] [--seed SEED]
                                        [--loso-model {fixed_l2_raw7,nested_regularized_prespecified}]

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST   TSV/CSV with dataset_id, analysis_variant, study_family,
                        audit_table, same_study_eligible, loso_representative, and
                        loso_target.
  --input-root INPUT_ROOT
                        Base directory for relative audit_table paths in the manifest.
  --output-dir OUTPUT_DIR
  --outer-folds OUTER_FOLDS
  --inner-folds INNER_FOLDS
  --selection-metric {average_precision,roc_auc,balanced_accuracy}
  --c-grid C_GRID
  --l1-ratio-grid L1_RATIO_GRID
  --same-study-min-positive SAME_STUDY_MIN_POSITIVE
  --same-study-min-negative SAME_STUDY_MIN_NEGATIVE
  --bootstrap BOOTSTRAP
  --seed SEED
  --loso-model {fixed_l2_raw7,nested_regularized_prespecified}
                        Fixed L2 seven-component transfer; nested elastic-net is
                        exploratory.
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --manifest | string | required | TSV/CSV with dataset_id, analysis_variant, study_family, audit_table, same_study_eligible, loso_representative, and loso_target. |
| --input-root | string | . | Base directory for relative audit_table paths in the manifest. |
| --output-dir | string | required | Destination for the command outputs. |
| --outer-folds | int | 5 | Outer cross-validation folds for performance estimation. |
| --inner-folds | int | 3 | Inner cross-validation folds for selecting model parameters. |
| --selection-metric | average_precision, roc_auc, balanced_accuracy | average_precision | Metric used to select model parameters. |
| --c-grid | string | 0.03,0.3,3 | Inverse regularization strengths to evaluate, separated by commas. |
| --l1-ratio-grid | string | 0,0.5,1 | Elastic net L1 mixing fractions to evaluate, separated by commas. |
| --same-study-min-positive | int | 10 | Minimum positives for same-study modeling. |
| --same-study-min-negative | int | 10 | Minimum negatives for same-study modeling. |
| --bootstrap | int | 2000 | Number of bootstrap draws. Zero disables resampling for transfer. |
| --seed | int | 20260728 | Seed for reproducible randomized steps in this command. |
| --loso-model | fixed_l2_raw7, nested_regularized_prespecified | fixed_l2_raw7 | Fixed L2 seven-component transfer; nested elastic-net is exploratory. |

## supervised-transfer

```text
usage: dsRNASeeker supervised-transfer [-h] --manifest MANIFEST --output-dir OUTPUT_DIR
                                       [--mode {directed,source-only,both}]
                                       [--bootstrap BOOTSTRAP] [--seed SEED]
                                       [--overwrite]

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST   Portable TSV/CSV: study_id, audit_table, label_definition,
                        analysis_variant; optional expected counts, study_family
  --output-dir OUTPUT_DIR
  --mode {directed,source-only,both}
  --bootstrap BOOTSTRAP
  --seed SEED
  --overwrite           Permit recomputing in an existing completed output directory
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --manifest | string | required | Portable TSV/CSV: study_id, audit_table, label_definition, analysis_variant; optional expected counts, study_family |
| --output-dir | string | required | Destination for the command outputs. |
| --mode | directed, source-only, both | both | Select directed transfer, source-only model selection or both. |
| --bootstrap | int | 500 | Number of bootstrap draws. Zero disables resampling for transfer. |
| --seed | int | 20261011 | Seed for reproducible randomized steps in this command. |
| --overwrite | sets True | False | Permit recomputing in an existing completed output directory |

## robustness

```text
usage: dsRNASeeker robustness [-h] --summary-in SUMMARY_IN [--output-dir OUTPUT_DIR]
                              [--case-label CASE_LABEL]
                              [--dominant-weight-threshold DOMINANT_WEIGHT_THRESHOLD]
                              [--agreement-tight-iqr AGREEMENT_TIGHT_IQR]
                              [--agreement-wide-iqr AGREEMENT_WIDE_IQR]

options:
  -h, --help            show this help message and exit
  --summary-in SUMMARY_IN
                        Existing TEpair_dsRNA_master.summary.with_RI.csv. No upstream
                        stages are rerun.
  --output-dir OUTPUT_DIR
                        Output directory for diagnostics. Default: directory containing
                        --summary-in.
  --case-label CASE_LABEL
                        Case label used in output filenames. If omitted, infer from
                        nearby adaptive-weight files when possible.
  --dominant-weight-threshold DOMINANT_WEIGHT_THRESHOLD
                        Descriptive threshold for flagging a single-component-dominated
                        ADPS solution; not an accuracy threshold.
  --agreement-tight-iqr AGREEMENT_TIGHT_IQR
                        Descriptive broad-profile percentile-IQR cutoff for tight rank
                        agreement.
  --agreement-wide-iqr AGREEMENT_WIDE_IQR
                        Descriptive broad-profile percentile-IQR cutoff above which rank
                        agreement is called wide/profile-sensitive.
```

| Option | Accepted type or choices | Default | Purpose |
|---|---|---|---|
| --summary-in | string | required | Existing TEpair_dsRNA_master.summary.with_RI.csv. No upstream stages are rerun. |
| --output-dir | string | unset | Output directory for diagnostics. Default: directory containing --summary-in. |
| --case-label | string | unset | Case label used in output filenames. If omitted, infer from nearby adaptive-weight files when possible. |
| --dominant-weight-threshold | float | 0.8 | Descriptive threshold for flagging a single-component-dominated ADPS solution; not an accuracy threshold. |
| --agreement-tight-iqr | float | 0.1 | Descriptive broad-profile percentile-IQR cutoff for tight rank agreement. |
| --agreement-wide-iqr | float | 0.25 | Descriptive broad-profile percentile-IQR cutoff above which rank agreement is called wide/profile-sensitive. |
