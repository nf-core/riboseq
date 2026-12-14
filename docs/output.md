# nf-core/riboseq: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report generated from the [full-sized test dataset](https://github.com/nf-core/test-datasets/tree/riboseq#full-test-dataset-origin) for the pipeline using a command similar to the one below:

```bash
nextflow run nf-core/riboseq -profile test_full,<docker/singularity/institute>
```

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [nf-core/riboseq: Output](#nf-coreriboseq-output)
  - [Introduction](#introduction)
  - [Pipeline overview](#pipeline-overview)
  - [Preprocessing](#preprocessing)
    - [cat](#cat)
    - [fq lint](#fq-lint)
    - [FastQC](#fastqc)
    - [UMI-tools extract](#umi-tools-extract)
    - [TrimGalore](#trimgalore)
    - [fastp](#fastp)
    - [Read length equalisation](#read-length-equalisation)
    - [BBSplit](#bbsplit)
    - [rRNA removal](#rrna-removal)
      - [SortMeRNA (default)](#sortmerna-default)
      - [Bowtie2](#bowtie2)
      - [RiboDetector](#ribodetector)
  - [Alignment](#alignment)
    - [STAR](#star)
    - [UMI dedup](#umi-dedup)
  - [Coverage tracks](#coverage-tracks)
  - [Riboseq-specific QC](#riboseq-specific-qc)
    - [Ribo-TISH quality](#ribo-tish-quality)
    - [Ribotricer detect-orfs QC outputs](#ribotricer-detect-orfs-qc-outputs)
    - [RiboCode metaplots](#ribocode-metaplots)
    - [riboWaltz QC](#ribowaltz-qc)
  - [Novel transcript discovery (StringTie / hybrid GTF)](#novel-transcript-discovery-stringtie--hybrid-gtf)
  - [Hybrid STAR alignment](#hybrid-star-alignment)
  - [ORF predictions](#orf-predictions)
    - [Ribo-TISH predict](#ribo-tish-predict)
    - [Ribotricer detect-orfs](#ribotricer-detect-orfs)
    - [RiboCode](#ribocode)
    - [Rp-Bp](#rp-bp)
    - [PRICE](#price)
    - [ORF catalogue (cross-sample)](#orf-catalogue-cross-sample)
    - [Per-ORF P-site quantification](#per-orf-p-site-quantification)
  - [P-site identification](#p-site-identification)
    - [riboWaltz](#ribowaltz)
    - [plastid](#plastid)
  - [Quantification](#quantification)
  - [Translational efficiency](#translational-efficiency)
    - [anota2seq outputs](#anota2seq-outputs)
    - [deltaTE outputs](#deltate-outputs)
    - [ORF-level DTE outputs](#orf-level-dte-outputs)
    - [Fold change plots](#fold-change-plots)
    - [Diagnostic plots](#diagnostic-plots)
      - [anota2seq diagnostic plots](#anota2seq-diagnostic-plots)
      - [deltaTE visualizations](#deltate-visualizations)
      - [Interpreting deltaTE diagnostic plots](#interpreting-deltate-diagnostic-plots)
    - [MultiQC](#multiqc)
  - [Workflow reporting and genomes](#workflow-reporting-and-genomes)
    - [Reference genome files](#reference-genome-files)
    - [Pipeline information](#pipeline-information)

## Preprocessing

### cat

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/fastq/`
  - `*.merged.fastq.gz`: If `--save_merged_fastq` is specified, concatenated FastQ files will be placed in this directory.

</details>

If multiple libraries/runs have been provided for the same sample in the input samplesheet (e.g. to increase sequencing depth) then these will be merged at the very beginning of the pipeline in order to have consistent sample naming throughout the pipeline. Please refer to the [usage documentation](https://nf-co.re/riboseq/usage#samplesheet-input) to see how to specify these samples in the input samplesheet.

### fq lint

<details markdown="1">
<summary>Output files</summary>

- `fq_lint/*`
  - `*.fq_lint.txt`: Linting report per library from `fq lint`.

> **NB:** You will see subdirectories here based on the stage of preprocessing for the files that have been linted, for example `raw`, `trimmed`.

</details>

[fq lint](https://github.com/stjude-rust-labs/fq) runs several checks on input FASTQ files. It will fail with a non-zero error code when issues are found, which will terminate the workflow execution. In the absence of this, the successful linting produces the logs you will find here.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

> **NB:** The FastQC plots in this directory are generated relative to the raw, input reads. They may contain adapter sequence and regions of low quality. To see how your reads look after adapter and quality trimming please refer to the FastQC reports in the `trimgalore/fastqc/` directory.
>
> When Trim Galore! trims the reads, it writes these raw reports itself (`--fastqc_raw`); the separate FastQC process writes them with `--skip_trimming` or for samples whose UMIs are extracted before trimming. Reports written by Trim Galore! keep its input name inside (for example `SRX11780879_trimmed_1_raw`).

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

### UMI-tools extract

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/umitools/`
  - `*.fastq.gz`: If `--save_umi_intermeds` is specified, FastQ files **after** UMI extraction will be placed in this directory.
  - `*.log`: Log file generated by the UMI-tools `extract` command.

</details>

[UMI-tools](https://github.com/CGATOxford/UMI-tools) and [UMICollapse](https://github.com/Daniel-Liu-c0deb0t/UMICollapse) deduplicate reads based on unique molecular identifiers (UMIs) to address PCR-bias. Firstly, the UMI-tools `extract` command removes the UMI barcode information from the read sequence and adds it to the read name. Secondly, reads are deduplicated based on UMI identifier after mapping as highlighted in the [UMI dedup](#umi-dedup) section.

To facilitate processing of input data which has the UMI barcode already embedded in the read name from the start, `--skip_umi_extract` can be specified in conjunction with `--with_umi`.

### TrimGalore

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/trimgalore/`
  - `*.fq.gz`: If `--save_trimmed` is specified, FastQ files **after** adapter trimming will be placed in this directory.
  - `*_trimming_report.txt`: Log file generated by Trim Galore!.
  - `*_trimming_report.json`: Trimming report in JSON format.
- `preprocessing/trimgalore/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for read 1 (_and read2 if paired-end_) **after** adapter trimming.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[Trim Galore!](https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/) performs quality and adapter trimming on FastQ files, and will automatically detect and trim the appropriate adapter sequence. The 2.x series is a self-contained Rust program with both adapter trimming and FastQC reporting built in, so it no longer wraps external Cutadapt or FastQC installations. It is the default trimming tool used by this pipeline, however you can use fastp instead by specifying the `--trimmer fastp` parameter. You can specify additional options for Trim Galore! via the `--extra_trimgalore_args` parameters.

> **NB:** The pipeline reserves threads for Trim Galore!'s non-worker roles, passing `--cores` as `task.cpus - 3` for single-end and `task.cpus - 4` for paired-end data, clamped to between 1 and 8. Multi-core trimming therefore requires more than 4 CPUs for single-end data and more than 5 for paired-end data, and the cap of 8 worker cores is reached at 11 and 12 CPUs respectively. Trim Galore! 2.x uses an N+4 thread model (N workers plus two decompressors, a batcher and a writer) and scales near-linearly up to `--cores 8`, beyond which gzip output I/O usually becomes the limiting factor rather than worker capacity. See the [Trim Galore! changelog](https://github.com/FelixKrueger/TrimGalore/blob/master/CHANGELOG.md) and the [discussion whilst adding this logic to the nf-core/atacseq pipeline](https://github.com/nf-core/atacseq/pull/65).

![MultiQC - Trim Galore! adapter length distribution plot](images/mqc_trim_galore_adapter_length.png)

### fastp

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/fastp/`
  - `*.fastq.gz`: If `--save_trimmed` is specified, FastQ files **after** adapter trimming will be placed in this directory.
  - `*.fastp.html`: Trimming report in html format.
  - `*.fastp.json`: Trimming report in json format.
- `preprocessing/fastp/log/`
  - `*.fastp.log`: Trimming log file.
- `preprocessing/fastp/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for read 1 (_and read2 if paired-end_) **after** adapter trimming.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[fastp](https://github.com/OpenGene/fastp) is a tool designed to provide fast, all-in-one preprocessing for FastQ files. It has been developed in C++ with multithreading support to achieve higher performance. fastp can be used in this pipeline for standard adapter trimming and quality filtering by setting the `--trimmer fastp` parameter. You can specify additional options for fastp via the `--extra_fastp_args` parameter.

![MultiQC - fastp filtered reads plot](images/mqc_fastp_plot.png)

### Read length equalisation

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/read_length_stats/`
  - `*.riboseq_readlength_stats.tsv`: Per-sample Ribo-seq read length statistics, produced by seqkit stats and used to derive the RNA-seq hard-trim target length.
- `preprocessing/read_length_equalisation/`
  - `*_equalised.fq.gz`: If `--save_trimmed` is specified, RNA-seq FastQ files hard-trimmed to match the Ribo-seq read length distribution.

</details>

When `--equalise_read_lengths` is specified, RNA-seq reads are hard-trimmed with Trim Galore! to the same length as the Ribo-seq reads (derived from the Ribo-seq read length statistics, or set explicitly via `--equalise_read_lengths_target`), removing read-length as a confound between the two library types before alignment-based TE quantification.

### BBSplit

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/bbsplit/`
  - `*.fastq.gz`: If `--save_bbsplit_reads` is specified FastQ files split by reference will be saved to the results directory. Reads from the main reference genome will be named "_primary_.fastq.gz". Reads from contaminating genomes will be named "_<SHORT_NAME>_.fastq.gz" where `<SHORT_NAME>` is the first column in `--bbsplit_fasta_list` that needs to be provided to initially build the index.
  - `*.txt`: File containing statistics on how many reads were assigned to each reference.

</details>

[BBSplit](http://seqanswers.com/forums/showthread.php?t=41288) is a tool that bins reads by mapping to multiple references simultaneously, using BBMap. The reads go to the bin of the reference they map to best. There are also disambiguation options, such that reads that map to multiple references can be binned with all of them, none of them, one of them, or put in a special "ambiguous" file for each of them.

This functionality would be especially useful, for example, if you have [mouse PDX](https://en.wikipedia.org/wiki/Patient_derived_xenograft) samples that contain a mixture of human and mouse genomic DNA/RNA and you would like to filter out any mouse derived reads.

The BBSplit index will have to be built at least once with this pipeline by providing [`--bbsplit_fasta_list`](https://nf-co.re/riboseq/parameters#bbsplit_fasta_list) which has to be a file containing 2 columns: short name and full path to reference genome(s):

```bash
mm10,/path/to/mm10.fa
ecoli,/path/to/ecoli.fa
sarscov2,/path/to/sarscov2.fa
```

You can save the index by using the [`--save_reference`](https://nf-co.re/riboseq/parameters#save_reference) parameter and then provide it via [`--bbsplit_index`](https://nf-co.re/riboseq/parameters#bbsplit_index) for future runs. As described in the `Output files` dropdown box above the FastQ files relative to the main reference genome will always be called `*primary*.fastq.gz`.

### rRNA removal

When `--remove_ribo_rna` is specified (default: true), the pipeline removes ribosomal RNA reads using one of three tools, selected via the `--ribo_removal_tool` parameter.

#### SortMeRNA (default)

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/sortmerna/`
  - `*.sortmerna.log`: Log file generated by SortMeRNA with information regarding reads that matched the reference database(s).
  - `*.fastq.gz`: If `--save_non_ribo_reads` is specified, FastQ files containing non-rRNA reads will be placed in this directory.

</details>

When `--ribo_removal_tool sortmerna` is used (the default), the pipeline uses [SortMeRNA](https://github.com/biocore/sortmerna) for the removal of ribosomal RNA. SortMeRNA uses k-mer matching against rRNA databases. By default, [rRNA databases](https://github.com/biocore/sortmerna/tree/master/data/rRNA_databases) defined in the SortMeRNA GitHub repo are used. You can see an example in the pipeline GitHub repository in `assets/rrna-db-defaults.txt` which is used by default via the `--ribo_database_manifest` parameter. Please note that commercial/non-academic entities require [`licensing for SILVA`](https://www.arb-silva.de/silva-license-information) for these default databases.

![MultiQC - SortMeRNA hit count plot](images/mqc_sortmerna.png)

#### Bowtie2

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/bowtie2_rrna/`
  - `*.bowtie2.log`: Log file generated by Bowtie2 with alignment statistics.
  - `*.pass2.bowtie2.log`: With `--ribo_removal_tool bowtie2_two_pass`, the log of the second (end-to-end) pass for single-end samples; MultiQC shows it as a `<sample>.pass2` row, whose rates are of the first pass's unaligned reads.
  - `*.fastq.gz`: If `--save_non_ribo_reads` is specified, FastQ files containing non-rRNA reads will be placed in this directory; with `bowtie2_two_pass`, those of the second pass.

</details>

When `--ribo_removal_tool bowtie2` is specified, the pipeline uses [Bowtie2](https://github.com/BenLangmead/bowtie2) for alignment-based rRNA removal. Reads are aligned against rRNA reference sequences specified via `--ribo_database_manifest`, and reads that align to rRNA are filtered out. The unaligned reads (non-rRNA) are kept for downstream analysis.

#### RiboDetector

> [!WARNING]
> RiboDetector has known issues with ONNX multiprocessing that can cause hangs in containerized environments. We recommend using SortMeRNA or Bowtie2 instead. See [hzi-bifo/RiboDetector#61](https://github.com/hzi-bifo/RiboDetector/pull/61) for details.

<details markdown="1">
<summary>Output files</summary>

- `preprocessing/ribodetector/`
  - `*.log`: Log file generated by RiboDetector.
  - `*.fastq.gz`: If `--save_non_ribo_reads` is specified, FastQ files containing non-rRNA reads will be placed in this directory.

</details>

When `--ribo_removal_tool ribodetector` is specified, the pipeline uses [RiboDetector](https://github.com/hzi-bifo/RiboDetector) for machine learning-based rRNA detection. RiboDetector uses a pre-trained neural network to identify rRNA reads without requiring a reference database. This makes it particularly useful for organisms that lack well-characterized rRNA sequences, or when you want to avoid database licensing requirements. The tool automatically determines the appropriate read length from your data.

## Alignment

### STAR

<details markdown="1">
<summary>Output files</summary>

- `alignment/star/original`
  - `*.Aligned.out.bam`: If `--save_align_intermeds` is specified the original BAM file containing read alignments to the reference genome will be placed in this directory.
  - `*.Aligned.toTranscriptome.out.bam`: If `--save_align_intermeds` is specified the original BAM file containing read alignments to the transcriptome will be placed in this directory.
- `alignment/star/sorted`
  - `*.genome.sorted.bam`: Coordinate-sorted genome BAM file for each sample
  - `*.genome.sorted.bam.bai`: Index for coordinate-sorted genome BAM file for each sample
  - `*.transcriptome.sorted.bam`: Coordinate-sorted transcriptome BAM file for each sample
  - `*.transcriptome.sorted.bam.bai`: Index for coordinate-sorted transcriptome BAM file for each sample
- `alignment/star/log/`
  - `*.SJ.out.tab`: File containing filtered splice junctions detected after mapping the reads.
  - `*.Log.final.out`: STAR alignment report containing the mapping results summary.
  - `*.Log.out` and `*.Log.progress.out`: STAR log files containing detailed information about the run. Typically only useful for debugging purposes.
- `alignment/star/unmapped/`
  - `*.fastq.gz`: If `--save_unaligned` is specified, FastQ files containing unmapped reads will be placed in this directory.
- `alignment/star/sorted/samtools_stats/`
  - SAMtools `*.sorted.bam.flagstat`, `*.sorted.bam.idxstats` and `*.sorted.bam.stats` files generated from the sorted alignment files.

</details>

[STAR](https://github.com/alexdobin/STAR) is a read aligner designed for splice aware mapping typical of RNA sequencing data. STAR stands for *S*pliced *T*ranscripts *A*lignment to a *R*eference, and has been shown to have high accuracy and outperforms other aligners by more than a factor of 50 in mapping speed, but it is memory intensive. Using `--aligner star_salmon` is the default alignment and quantification option.

The STAR section of the MultiQC report shows a bar plot with alignment rates: good samples should have most reads as _Uniquely mapped_ and few _Unmapped_ reads.

![MultiQC - STAR alignment scores plot](images/mqc_star.png)

The original BAM files generated by the selected alignment algorithm are further processed with [SAMtools](http://samtools.sourceforge.net/) to sort them by coordinate, for indexing, as well as to generate read mapping statistics.

![MultiQC - SAMtools alignment scores plot](images/mqc_samtools_mapped.png)

![MultiQC - SAMtools mapped reads per contig plot](images/mqc_samtools_idxstats.png)

### UMI dedup

<details markdown="1">
<summary>Output files</summary>

- `alignment/star/deduplicated`
  - `<SAMPLE>.umi_dedup.sorted.bam`: If `--save_umi_intermeds` is specified the UMI deduplicated, coordinate sorted BAM file containing read alignments will be placed in this directory.
  - `<SAMPLE>.umi_dedup.sorted.bam.bai`: If `--save_umi_intermeds` is specified the BAI index file for the UMI deduplicated, coordinate sorted BAM file will be placed in this directory.
  - `<SAMPLE>.umi_dedup.sorted.bam.csi`: If `--save_umi_intermeds --bam_csi_index` is specified the CSI index file for the UMI deduplicated, coordinate sorted BAM file will be placed in this directory.
- `alignment/star/deduplicated/log/`
  - `*_edit_distance.tsv`: Reports the (binned) average edit distance between the UMIs at each position (UMI-tools only).
  - `*_per_umi.tsv`: UMI-level summary statistics (UMI-tools only).
  - `*_per_umi_per_position.tsv`: Tabulates the counts for unique combinations of UMI and position (UMI-tools only).
  - `*.log`: log from UMI deduplication tool.

The content of the files above is explained in more detail in the [UMI-tools documentation](https://umi-tools.readthedocs.io/en/latest/reference/dedup.html#dedup-specific-options).

</details>

After extracting the UMI information from the read sequence (see [UMI-tools extract](#umi-tools-extract)), the second step in the removal of UMI barcodes involves deduplicating the reads based on both mapping and UMI barcode information. UMI deduplication can be carried out either with [UMI-tools](https://github.com/CGATOxford/UMI-tools) or [UMICollapse](https://github.com/Daniel-Liu-c0deb0t/UMICollapse), set via the `umi_dedup_tool` parameter. The output BAM files are the same, though UMI-tools has some additional outputs, as described above. Either method will generate a filtered BAM file after the removal of PCR duplicates.

## Coverage tracks

The pipeline produces coverage tracks in bigWig format. In the case of stranded libraries, two tracks are created per sample - one for the coverage of the forward strand and one for the reverse strand. In the case of unstranded libraries, only one track is created.

- `coverage`
  - `<SAMPLE>.forward.bigWig`: Coverage on the forward strand (only created for stranded libraries)
  - `<SAMPLE>.reverse.bigWig`: Coverage on the reverse strand (only created for stranded libraries)
  - `<SAMPLE>.unstranded.bigWig`: Sum of coverage of forward and reverse strand (only created for unstranded libraries)

## Riboseq-specific QC

Read distribution metrics around annotated protein coding regions or based on alignments alone, plus related metrics.

### Ribo-TISH quality

<details markdown="1">
<summary>Output files</summary>

- `riboseq_qc/ribotish/`
  - `*_qual.txt`: text-format data on read distribution around annotated protein coding regions on user provided transcripts
  - `*_qual.pdf`: PDF-format representation of read distribution around annotated protein coding regions on user provided transcripts
  - `*.para.py`: P-site offsets for different reads lengths in python code dict format
  </details>

[Ribo-TISH](https://github.com/zhpn1024/ribotish) quality control analyzes the distribution of ribosome-protected fragment (RPF) reads around annotated coding sequences. Key metrics include read length distribution and reading frame periodicity, which are essential for assessing ribosome profiling data quality.

![MultiQC - Ribo-TISH read length distribution](images/mqc_ribotish_read_length.png)

![MultiQC - Ribo-TISH frame proportions](images/mqc_ribotish_frame_proportions.png)

### Ribotricer detect-orfs QC outputs

Produced only when `--run_ribotricer true` is set. Ribotricer is opt-in because its ORF-score column is rank-unstable across biological replicates; its binary calls are still usable but its scores are excluded from cross-caller rank aggregation.

<details markdown="1">
<summary>Output files</summary>

- `riboseq_qc/ribotricer/`
  - `*_read_length_dist.pdf`: PDF-format read length distribution as quality control
  - `*_metagene_plots.pdf`: Metagene plots for quality control
  - `*_protocol.txt`: txt file containing inferred protocol if it was inferred (not supplied as input)
  - `*_bam_summary.txt`: Read counts in total and per read length; lengths with fewer reads than Ribotricer's `--meta-min-reads` (default 100,000) are not used
  - `*_metagene_profiles_5p.tsv`: Metagene profile aligning with the start codon
  - `*_metagene_profiles_3p.tsv`: Metagene profile aligning with the stop codon
- `other/ribotricer/`
  - `*_pos.wig` and `*_neg.wig`: Forward- and reverse-strand read coverage tracks produced as a side effect of Ribotricer's `detect-orfs` step
  </details>

### RiboCode metaplots

<details markdown="1">
<summary>Output files</summary>

- `riboseq_qc/ribocode/`
  - `*_config.txt`: Configuration file containing P-site offsets for different read lengths
  - `*.pdf`: Metaplot showing read density around start and stop codons
  </details>

The metaplots step automatically determines which read lengths show 3-nucleotide periodicity and computes P-site offsets for each. These are written to the config file, which is then used by RiboCode for ORF detection.

:::note
If this step fails with `ERROR: metaplots created config file with no data`, it means none of the read lengths in your data passed the periodicity significance tests. This is a [known issue](https://github.com/xryanglab/RiboCode/issues/62) with RiboCode's default thresholds. You can relax them via:

```bash
--extra_ribocode_metaplots_args '-pv1 0.05 -pv2 0.05 -f0_percent 0.5'
```

Check the metaplots PDF output to verify that your data shows reasonable periodicity before relaxing thresholds further. The [riboWaltz QC](#ribowaltz-qc) plots (frame distribution and metaprofiles) can also help you assess data quality.
:::

### riboWaltz QC

Produced unless `--skip_ribowaltz` is set.

<details markdown="1">
<summary>Output files</summary>

- `riboseq_qc/ribowaltz/`
  - `*.length_distribution.pdf`: Distribution of read lengths per sample
  - `*.ends_heatmap.pdf`: Meta-heatmaps of read extremities around start and stop codons for each read length
  - `*.length_bins_for_psite.pdf`: Distribution of read lengths used to derive P-site offsets per sample
  - `*.psite_region.pdf`: P-site region distribution per sample
  - `*.metaprofile_psite.pdf`: P-site metaprofiles around start and stop codons per sample
  - `*.frames.pdf`: P-site frame distribution per sample
  - `*.frames_stratified.pdf`: P-site frame distribution for each read length per sample
  - `*.codon_usage.pdf`: Codon usage index per sample
  - `*.tsv`: The data behind each plot, one TSV per PDF, which feed the riboWaltz section of the MultiQC report
  </details>

## Novel transcript discovery (StringTie / hybrid GTF)

When `--skip_stringtie false` is set, [StringTie](https://ccb.jhu.edu/software/stringtie/) is run per sample in reference-guided mode on RNA-seq BAMs and the per-sample assemblies are merged. Alternatively, when `--novel_gtf` is supplied, StringTie is skipped and the user-supplied GTF is used as the novel-transcript source. Either source is then classified against the reference with [gffcompare](https://ccb.jhu.edu/software/stringtie/gffcompare.shtml), filtered to the user-configured class codes (`--gffcompare_class_codes`, default `u`), optionally cleaned with an rRNA/repeat blacklist (`--rrna_blacklist`), and concatenated with the canonical reference to produce a hybrid annotation.

The hybrid GTF is published as a side product and exposed on the `hybrid_gtf` workflow channel. With no novel-transcript source configured, the channel equals the canonical backbone. When `--extended_orf_analysis true` is set, the genome-BAM ORF callers (Ribo-TISH `predict`, Ribotricer) and RiboCode consume the hybrid GTF; RiboCode additionally consumes a hybrid transcriptome BAM from a second STAR pass (see [Hybrid STAR alignment](#hybrid-star-alignment) below).

<details markdown="1">
<summary>Output files</summary>

- `transcript_assembly/stringtie/`
  - `<SAMPLE>.denovo.transcripts.gtf`: Per-sample reference-guided assembly (only produced when StringTie ran; the `.denovo` prefix marks these as inputs to the merge step).
  - `stringtie_merge.gtf`: Merged annotation produced by `stringtie --merge` across all per-sample assemblies. Novel transcripts appear with `MSTRG.*` IDs. Absent when `--novel_gtf` is used.
  - `gffcompare/`: Full gffcompare output (`*.annotated.gtf`, `*.stats`, `*.tracking`, `*.loci`, etc.) classifying novel transcripts against the full reference annotation.
  - `stringtie_merge_filtered.gtf` (`novel_gtf_filtered.gtf` when `--novel_gtf` is used): Novel transcripts retained after the gffcompare class-code filter (default class `u` = intergenic only).
  - `stringtie_merge_blacklisted.gtf` (`novel_gtf_blacklisted.gtf` when `--novel_gtf` is used): Class-filtered novel transcripts after the optional rRNA/repeat blacklist intersect (only present when `--rrna_blacklist` is supplied). The intersect removes rows one by one, so this file can hold exons whose transcript row was removed; the hybrid GTF keeps or drops each transcript whole.
  - `hybrid_reference.gtf`: Canonical reference records followed by the filtered novel records, with a synthesised `gene` row for each novel gene absent from the canonical backbone. Exposed as the `hybrid_gtf` workflow emit channel.

</details>

## Hybrid STAR alignment

When `--extended_orf_analysis true` is set (and a novel-transcript source is configured), the pipeline runs a second STAR pass against a hybrid transcriptome so RiboCode can see novel intergenic transcripts. The hybrid transcriptome FASTA is extracted from the hybrid GTF with `gffread -w`, a hybrid STAR index is built against the original genome FASTA with the hybrid GTF as `--sjdbGTFfile`, and the Ribo-seq reads are re-aligned against that index. See [Extended ORF discovery in usage.md](usage.md#extended-orf-discovery) for the rationale and cost trade-off.

The second pass runs only on Ribo-seq samples (RNA-seq and TI-seq do not feed RiboCode). riboWaltz and Salmon continue to read the primary reference-transcriptome BAM, and plastid P-site quantification the canonical backbone, regardless of `--extended_orf_analysis`.

<details markdown="1">
<summary>Output files</summary>

- `alignment/hybrid_star/`
  - `hybrid_transcriptome.fasta`: Spliced transcript sequences extracted from the hybrid GTF (only published when `--save_reference` is set).
  - `original/`: Original (unsorted) hybrid genome and transcriptome BAMs from STAR (only published when `--save_align_intermeds` is set).
  - `sorted/`: Coordinate-sorted hybrid BAMs and their indices (only published when `--save_align_intermeds` is set).
  - `sorted/samtools_stats/`: `samtools stats`, `flagstat`, `idxstats` for the hybrid alignments.
  - `log/`: STAR log files (`*.Log.final.out`, `*.Log.out`, `*.Log.progress.out`, `*.SJ.out.tab`) for the hybrid pass.
  - `unmapped/`: Unmapped reads from the hybrid pass (only published when `--save_unaligned` is set).
  - `deduplicated/`: UMI-deduplicated hybrid BAMs, indices and dedup logs (only published when `--save_align_intermeds` or `--save_umi_intermeds` is set).
- `genome/index/hybrid_star/star/`
  - Hybrid STAR index (only published when `--save_reference` is set).

</details>

## ORF predictions

### Ribo-TISH predict

<details markdown="1">
<summary>Output files</summary>

- `orf_predictions/ribotish/`
  - `*_pred.txt` thresholded ORF predictions from Ribo-TISH
  - `*_all.txt` unthresholded ORF predictions from Ribo-TISH
  - `*_transprofile.py` RPF P-site profile for each transcript from Ribo-TISH
- `orf_predictions/ribotish_all/`
  - `allsamples_pred.txt` thresholded ORF predictions from Ribo-TISH ran over all samples at once
  - `allsamples_all.txt` unthresholded ORF predictions from Ribo-TISH ran over all samples at once
  - `allsamples_transprofile.py` RPF P-site profile for each transcript from Ribo-TISH ran over all samples at once
  </details>

When `--extended_orf_analysis true` is set (and a novel-transcript source is configured), Ribo-TISH `predict` runs against the hybrid GTF with the canonical backbone supplied as the secondary annotation (`-a`). The output tables then include rows for novel intergenic ORFs alongside annotated ORFs; novel calls are reported with `TisType=Novel` and classified against the canonical backbone. See [Extended ORF discovery in usage.md](usage.md#extended-orf-discovery).

### Ribotricer detect-orfs

<details markdown="1">
<summary>Output files</summary>

- `orf_predictions/ribotricer/`
  - `*_candidate_orfs.tsv`: Candidate ORF index generated from the reference annotation
  - `*_translating_ORFs.tsv` TSV with ORFs assessed as translating in the assocciated BAM file
  - `*_psite_offsets.txt`: If the P-site offsets are not provided, txt file containing the derived relative offsets
  </details>

When `--extended_orf_analysis true` is set (and a novel-transcript source is configured), Ribotricer `prepare-orfs` runs against the hybrid GTF. The translating-ORFs TSV then includes novel intergenic ORFs (Ribotricer auto-labels CDS-absent transcripts as `novel` ORF type). See [Extended ORF discovery in usage.md](usage.md#extended-orf-discovery).

### RiboCode

<details markdown="1">
<summary>Output files</summary>

- `orf_predictions/ribocode/`
  - `*.txt`: ORF predictions with coordinates, read counts, and translation scores
  - `*_collapsed.txt`: Collapsed ORF predictions removing redundant isoforms
  - `*_updated.gtf`: GTF with start/stop codon annotations added by `GTFupdate`, used to prepare the RiboCode transcript index.
  - `annotation/`: Transcript index (sequences, CDS positions, pyfasta sidecars) built by `prepare_transcripts`, consumed by the RiboCode ORF-calling step.
  </details>

RiboCode uses the P-site offsets from the metaplots step to identify translated ORFs. If RiboCode fails with `Error, can not determine the P-site locations`, this means the metaplots config file had no valid entries. See the [metaplots troubleshooting note above](#ribocode-metaplots) for how to address this.

When `--extended_orf_analysis true` is set (and a novel-transcript source is configured), RiboCode is fed the hybrid GTF as its annotation source and the hybrid transcriptome BAM from the [second STAR pass](#hybrid-star-alignment). The ORF prediction tables then include rows for novel intergenic transcripts alongside annotated ORFs. See [Extended ORF discovery in usage.md](usage.md#extended-orf-discovery).

:::warning
The `-f0_percent`, `-pv1`, and `-pv2` parameters belong to the **metaplots** step, not to RiboCode itself. Pass them via `--extra_ribocode_metaplots_args`, not via RiboCode's own ext.args.
:::

If RiboCode is not needed for your analysis, you can skip it entirely with `--skip_ribocode`.

### Rp-Bp

<details markdown="1">
<summary>Output files</summary>

- `orf_predictions/rpbp/`
  - `*.predicted-orfs.bed.gz`: per-sample predicted-ORF BED with Bayes factor scores (column 5) after the final-prediction-set filter (`--select-longest-by-stop --select-best-overlapping`).
  - `*.predicted-orfs.dna.fa`: per-sample predicted-ORF nucleotide FASTA matching the BED.
  - `*.predicted-orfs.protein.fa`: per-sample predicted-ORF protein FASTA matching the BED.
  - `*.annotated.bed.gz`, `*.orfs-genomic.annotated.bed.gz`, `*.orfs-exons.annotated.bed.gz`: intermediate genome/ORF annotation BEDs from `prepare-rpbp-genome` (only published when `--save_reference` is set).
  - `*.orfs-labels.annotated.tab.gz`: Rp-Bp's positional label for every candidate ORF from `label-orfs` (only published when `--save_reference` is set).
  - `*.metagene.csv.gz`: per-sample metagene profile around annotated translation starts.
  - `*.metagene-bayes.csv.gz`: per-sample metagene periodicity Bayes factors.
  - `*.offsets.csv.gz`: per-sample periodic offsets selected from the metagene Bayes factors.
  - `*.lengths-offsets.tsv`: per-sample periodic read lengths and offsets used for ORF profiling.
  - `*.profiles.mtx.gz`: per-sample sparse ORF profile matrix.
  - `*.bayes-factors.bed.gz`: per-sample ORF-level Bayes factors, upstream of the final-prediction-set filter above.

</details>

Produced only when `--run_rpbp true` is set. Rp-Bp's Bayesian fit is slow (~20-24h per replicate at genome-wide scale); see [Rp-Bp in usage.md](usage.md#rp-bp-opt-in-overnight). Rp-Bp's Bayes factor is stable across replicates and is retained in the cross-caller rank-aggregation set. When `--extended_orf_analysis true` is set, Rp-Bp consumes the full reference with the novel intergenic genes appended, and so reports novel intergenic ORFs alongside annotated ones. Rp-Bp ORFs take their `orf_class` from Rp-Bp's own `label-orfs` labels, kept in `orf_type_native`; `ncORF` (an ORF inside a transcript without a CDS, including novel transcripts under extended-ORF analysis) maps to `novel_u`.

### PRICE

<details markdown="1">
<summary>Output files</summary>

- `genome/index/price/`: Gedi `.oml` genome index plus binary sidecar files (built once per reference by `gedi -e IndexGenome`). Only published when `--save_reference` is set; PRICE itself always reads the index from the work directory.
- `orf_predictions/price/`
  - `${prefix}.orfs.tsv`: cohort-level PRICE ORF table (Gene, Id, Location, Type, Start, Range, p value, per-condition + Total counts).
  - `${prefix}.orfs.cit`, `${prefix}.orfs.cit.metadata.json`, `${prefix}.signal.tsv`, `${prefix}.param`: PRICE companion artefacts (CIT index, signal-to-noise data, parameter log).

</details>

Produced only when `--run_price true` is set. PRICE is invoked once across the riboseq cohort (it estimates a shared codon-position model by EM). When `--extended_orf_analysis true` is set, the IndexGenome step builds the index from the full reference with the novel intergenic genes appended, so PRICE can discover ORFs on novel intergenic transcripts.

### ORF catalogue (cross-sample)

<details markdown="1">
<summary>Output files</summary>

- `orf_predictions/catalogue/normalised/`
  - `*.normalised.bed12`: per-sample, per-caller BED12 of called ORFs in genomic coordinates (multi-exon blocks for spliced ORFs).
  - `*.normalised.tsv`: matching sidecar with caller, sample id, ORF class (`canonical_cds`, `uORF`, `uoORF`, `dORF`, `doORF`, `intORF`, `novel_u`, `other`), amino-acid length, the caller's score, the caller's own label in `orf_type_native`, the `is_smorf` length flag, and the genomic columns `orf_class_genomic` and `gffcompare_class_code` ([below](#genomic-orf-class)).
- `orf_predictions/catalogue/`
  - `*.catalogue.bed12`: merged, deduplicated ORF catalogue (BED12, stable `orf_NNNNNNNN` ids in column 4).
  - `*.catalogue.tsv`: per-ORF table with `called_by_<caller>` binary columns for every caller in the runtime-enabled set and `score_<caller>` columns for Ribo-TISH / RiboCode / Rp-Bp / PRICE (Ribotricer scores are excluded). Includes `orf_class`, `aa_length`, `is_smorf`, host `gene_id` and `transcript_id`, plus `orf_type_native` listing every caller-native label in the cluster, the representative's `orf_class_genomic`, and every member's `gffcompare_class_code`.
  - `*.orf_to_gene.tsv`: ORF-to-gene mapping. An ORF that maps to multiple host transcripts/genes gets multiple rows here; downstream gene-level aggregation collapses by `gene_id`.
  - `*.catalogue.aa.fasta`: amino-acid FASTA of every catalogue ORF, keyed by `orf_NNNNNNNN`. Produced by `bedtools getfasta` on the merged BED12 followed by `seqkit translate`.
  - `*.catalogue.mqc.tsv`: per-class ORF counts surfaced as a MultiQC custom-content table.
- `orf_predictions/catalogue/consensus/`
  - `*.consensus.bed12`, `*.consensus.tsv`, `*.consensus.orf_to_gene.tsv`: the catalogue filtered to ORFs supported by at least `--orf_min_callers` distinct callers and recurring in at least `--orf_min_samples` samples. Identical to the full catalogue at the defaults (1/1); raise either for a higher-confidence subset. The full catalogue above is always published regardless.

</details>

Produced only when `--extended_orf_analysis true` is set and at least one ORF caller is enabled. The catalogue runs once per pipeline invocation (cohort-level, not per sample) and merges per-sample per-caller calls by clustering strategy. `orf_class` selects the strategy but is never part of a grouping key, because callers disagree on class for the same ORF and keying on it would emit one row per disagreeing caller:

- **Annotated CDS** are grouped by `transcript_id` and then clustered by 80% reciprocal overlap within the transcript, so different intron chains aren't merged into a single entry while a short truncated variant still stays a separate row from the full-length CDS.
- **Transcript-anchored ORFs** (`uORF`, `uoORF`, `dORF`, `doORF`, `intORF`, `other`) are collapsed by transcript, strand and outer span.
- **ORFs without an annotated CDS on their transcript** (`novel_u`: novel transcripts and annotated non-coding ones) are clustered by 80% reciprocal overlap on their exon blocks.
- **Small ORFs** (`is_smorf`, i.e. `aa_length` ≤ `--smorf_max_aa`, default 100) are additionally peptide-level deduplicated with MMseqs2 (`--min-seq-id 0.9 -c 0.8`) on the `*.catalogue.aa.fasta` (from `bedtools getfasta` + `seqkit translate`), folding each multi-member cluster to one representative (GENCODE convention, Mudge et al. 2022). `--skip_orf_collapse` publishes the coordinate-merged catalogue without this step.
- **Cross-caller consensus** is recorded by setting `called_by_<caller> = 1` for every caller that contributed a member of the cluster, plus a per-caller score column.

`orf_class` is purely positional and never encodes length; use `is_smorf` to select small ORFs. Not every caller can report every class — Ribo-TISH's `5'UTR` covers both `uORF` and `uoORF`, PRICE's vocabulary has no `doORF`, and Rp-Bp's `Overlap` and `Suspect` are `other` — so a class missing for one caller is a tool limitation rather than evidence about the ORF. `orf_type_native` preserves each caller's own label so these decisions stay auditable.

#### Genomic ORF class

`orf_class_genomic` places each ORF against the reference annotation (the annotated transcripts: `--gtf`, plus any `--canonical_gtf` transcript it lacks; not the novel ones), strand- and frame-aware and independently of the caller and of the transcript the ORF was called on. `gffcompare_class_code` is the gffcompare class code of the novel transcript the ORF was called on, empty for ORFs on reference transcripts. Together they show when a `novel_u` ORF is a known protein: with `--gffcompare_class_codes` including `j`, an ORF on a new isoform of a known gene can come out `novel_u` while `orf_class_genomic` reads `canonical_cds` or `cds_variant`.

| `orf_class_genomic` | Against a same-strand reference transcript                                              |
| ------------------- | --------------------------------------------------------------------------------------- |
| `canonical_cds`     | exon blocks equal its CDS (3′ end ±3 bp for the stop codon)                             |
| `cds_variant`       | ends at its CDS stop, otherwise different (extension, truncation, alternative splicing) |
| `cds_inframe`       | other stop; at least half of the bases shared with the CDS are in its frame             |
| `intORF`            | inside the CDS, entirely out of frame                                                   |
| `uoORF` / `doORF`   | starts upstream / ends downstream of the CDS, overlapping it out of frame               |
| `uORF` / `dORF`     | on its exons, entirely upstream / downstream of the CDS                                 |
| `ncORF`             | on a non-coding transcript, touching no coding CDS                                      |
| `other`             | on its exons, none of the above                                                         |
| `intronic`          | within its span, on none of its exons                                                   |
| `antisense`         | no same-strand transcript; overlaps an opposite-strand one                              |
| `intergenic`        | overlaps no reference transcript                                                        |

The most specific class over all reference transcripts wins, in table order. Points to note:

- `canonical_cds` is stricter than in `orf_class`, which also holds extended and truncated calls (here `cds_variant`); `other` differs between the two columns too.
- A catalogue row reports its representative's class, so a gene's main ORF can read `cds_variant` when the representative is an extended call.
- `cds_inframe` has no minimum overlap: a short in-frame overlap qualifies.
- On a transcript tagged `cds_start_NF` or `cds_end_NF`, the upstream (`uORF`, `uoORF`) or downstream (`dORF`, `doORF`) classes respectively are not assigned against that transcript (the ORF reads `other` there); on a `cds_end_NF` transcript, `canonical_cds` and `cds_variant` need an exact stop match.
- CDSs on `nonsense_mediated_decay` and `non_stop_decay` transcripts do not count as coding, so an annotated call on such an isoform usually reads `cds_inframe` or `cds_variant`. To count them, pass a custom config with `-c` that keeps the pipeline's `--smorf-max-aa`:

  ```groovy
  process {
      withName: '.*:ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE:CUSTOM_ORFNORMALISE' {
          ext.args = { "--smorf-max-aa ${params.smorf_max_aa} --noncoding-biotypes ''" }
      }
  }
  ```

- A catalogue row's `gffcompare_class_code` lists the codes of every merged member; the small-ORF collapse folds members across loci, so a code can come from any of them.
- Both columns are empty for an ORF on a chromosome the GTF does not cover, or whose exon blocks the normaliser could not recover, or that has no strand.

Host `gene_id` and `transcript_id` are resolved, and transcript-coordinate calls lifted to the genome, against the union of the full multi-isoform annotation (`--gtf`, plus any `--canonical_gtf` transcript it lacks) and the filtered novel transcripts. The callers do not all receive the same annotation (PRICE takes the full multi-isoform reference, the genome-BAM callers the canonical backbone), so only that union covers every transcript an ORF can be reported on. It is also the reference the ORF-level DTE RNA denominator is quantified against, so catalogue gene ids join directly against that matrix.

### Per-ORF P-site quantification

When `--extended_orf_analysis true` is set together with plastid (i.e. `--skip_plastid false`, the default), the cohort catalogue is also used to count in-frame P-sites at ORF resolution. The output is a single matrix with one row per catalogue ORF and one column per Ribo-seq sample.

<details markdown="1">
<summary>Output files</summary>

- `quantification/orf_level/`
  - `*.orf_inframe_psites.bed`: cohort-level BED6 of codon-start positions, one row per in-frame nucleotide per ORF. Frame is defined by each ORF's own start codon (the A of ATG = frame 0), not by the GTF `phase` field. Generated once per pipeline run from `orf_catalogue.bed12`.
  - `orf_psite_counts.tsv`: ORF x sample raw in-frame P-site count matrix. First column `orf_id`; remaining columns are sample ids in lexicographic order. Zero-filled for ORFs absent from a sample. Produced once per pipeline run from the per-sample bedtools-intersect counts.

</details>

This sits alongside the gene-level matrix (`quantification/inframe_psite/gene_counts.tsv`) - the gene-level path still drives translational-efficiency analysis in this release; the ORF matrix is consumed by the per-ORF DTE step tracked separately. Same-frame overlapping ORFs (e.g. nested same-frame uORFs / N-terminally extended isoforms) currently double-count shared codon-start positions; this matches the literature default for the bedtools-intersect counting approach and will be revisited if it becomes empirically significant.

## P-site identification

### riboWaltz

P-sites are identified by passing transcriptome-level alignment BAM files to riboWaltz, producing the following outputs:

<details markdown="1">
<summary>Output files</summary>

- `psites/ribowaltz/`
  - `*.best_offset.txt`: Text file with the extremity used for the offset correction step and the best offset for each sample
  - `*.psite_offset.tsv`: TSV file containing P-site offsets for each read length
  - `*.psite.tsv`: TSV file containing P-site transcriptomic coordinates and information for each alignment
  - `*.codon_coverage_rpf.tsv`: TSV file with codon-level RPF coverage for each transcript
  - `*.codon_coverage_psite.tsv`: TSV file with codon-level P-site coverage for each transcript
  - `*.cds_coverage_psite.tsv`: TSV file with CDS P-site in-frame counts for each transcript
  - `*nt_coverage_psite.tsv`: TSV file with CDS P-site in-frame counts for each transcript, excluding P-sites within defined distances to start and stop codons (defined by passing `--exclude_start` and `--exclude_stop` with the number of nucleotides)
- `psites/ribowaltz/offset_plot/<SAMPLE>/`
  - `*.pdf`: P-site offset plots for each read length

  </details>

riboWaltz's QC plots and their data are published to `riboseq_qc/ribowaltz/` (see [riboWaltz QC](#ribowaltz-qc)).

### plastid

P-sites are identified by passing genome-level alignment BAM files to plastid, producing the following outputs:

<details markdown="1">
<summary>Output files</summary>

- `psites/plastid/metagene/`
  - `*.filtered_rois.bed` and `*.filtered_rois.txt`: Position of CDS start for each gene in BED or TXT format; used for metagene analysis
  - `*_metagene_profiles.txt`: Matrix containing the distances of the 5' read ends to the CDS start position for each read length
- `psites/plastid/offsets/`
  - `*_p_offsets.png`: Graphical illustrations of the metagene profiles
  - `*_p_offsets.txt`: Selected Optimal p-site offset for each read length
- `psites/plastid/tracks/`
  - `*.bedgraph`: Forward- and reverse-strand P-site bedGraph tracks, mapped at each read's P-site offset, for visualisation in a genome browser

  </details>

## Quantification

Quantification is done by passing transcriptome-level alignment BAM files to Salmon, producing the following outputs:

<details markdown="1">
<summary>Output files</summary>

- `quantification/`
  - `tx2gene.tsv`: Tab-delimited file containing gene to transcripts ids mappings.
- `quantification/salmon/`
  - salmon.merged.gene_counts.tsv`: Matrix of gene-level raw counts across all samples.
  - salmon.merged.gene_tpm.tsv`: Matrix of gene-level TPM values across all samples.
  - salmon.merged.gene.rds`: RDS object that can be loaded in R that contains a [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) container with the TPM (`abundance`), estimated counts (`counts`) and transcript length (`length`) in the assays slot for genes.
  - salmon.merged.gene_counts_scaled.tsv`: Matrix of gene-level library size-scaled counts across all samples.
  - salmon.merged.gene\_\_scaled.rds`: RDS object that can be loaded in R that contains a [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) container with the TPM (`abundance`), estimated library size-scaled counts (`counts`) and transcript length (`length`) in the assays slot for genes.
  - salmon.merged.gene_counts_length_scaled.tsv`: Matrix of gene-level length-scaled counts across all samples.
  - salmon.merged.gene_length_scaled.rds`: RDS object that can be loaded in R that contains a [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) container with the TPM (`abundance`), estimated length-scaled counts (`counts`) and transcript length (`length`) in the assays slot for genes.
  - salmon.merged.transcript_counts.tsv`: Matrix of isoform-level raw counts across all samples.
  - salmon.merged.transcript_tpm.tsv`: Matrix of isoform-level TPM values across all samples.
  - salmon.merged.transcript.rds`: RDS object that can be loaded in R that contains a [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) container with the TPM (`abundance`), estimated isoform-level raw counts (`counts`) and transcript length (`length`) in the assays slot for transcripts.

  </details>

Raw outputs from Salmon are available for each sample:

<details markdown="1">
<summary>Output files</summary>

- `quantification/salmon/<SAMPLE>/`
  - `aux_info/`: Auxiliary info e.g. versions and number of mapped reads.
  - `cmd_info.json`: Information about the Salmon quantification command, version and options.
  - `lib_format_counts.json`: Number of fragments assigned, unassigned and incompatible.
  - `libParams/`: Contains the file `flenDist.txt` for the fragment length distribution.
  - `logs/`: Contains the file `salmon_quant.log` giving a record of Salmon's quantification.
  - `quant.genes.sf`: Salmon _gene_-level quantification of the sample, including feature length, effective length, TPM, and number of reads.
  - `quant.sf`: Salmon _transcript_-level quantification of the sample, including feature length, effective length, TPM, and number of reads.

  </details>

When the parameter `--te_quantification_method plastid_psite` is used, the following additional outputs are generated:

<details markdown="1">
<summary>Output files</summary>

- `quantification/inframe_psite/`
  - `gene_counts.tsv`: Count matrix containing alignment-based RNA-seq expression quantification and Ribo-seq quantification based on in-frame P-sites.

  </details>

When the parameter `--te_quantification_method pseudo` is used, reads are quantified directly against the transcriptome by the tool named in `--pseudo_aligner`, and the results are written to a directory named after it:

<details markdown="1">
<summary>Output files</summary>

- `quantification/salmon_te_pseudo/` or `quantification/kallisto_te_pseudo/`
  - `<SAMPLE>/`: Raw per-sample output from Salmon or kallisto.
  - `*.merged.te_pseudo.*`: tximport gene- and transcript-level matrices across all samples, in the same layout as `quantification/salmon/` above.
  - `*.merged.gene_counts.te_pseudo.SummarizedExperiment.rds` / `*.merged.transcript_counts.te_pseudo.SummarizedExperiment.rds`: SummarizedExperiment containers for the merged matrices.
  - `tx2gene.tsv`: Tab-delimited transcript to gene id mapping used for the summarisation.

  </details>

## Translational efficiency

The pipeline supports two methods for translational efficiency analysis: anota2seq (default) and deltaTE. The method used depends on the `--translational_efficiency_method` parameter.

### anota2seq outputs

anota2seq produces the following outputs:

<details markdown="1">
<summary>Output files</summary>

- `translational_efficiency/anota2seq`
  - `*.total_mRNA.anota2seq.results.tsv`: anota2seq results for the 'total mRNA' analysis, describing differences in RNA levels across conditions for RNA-seq samples. See https://rdrr.io/bioc/anota2seq/man/anota2seqGetOutput.html for description of output columns.
  - `*.translated_mRNA.anota2seq.results.tsv`: anota2seq results for the 'translated mRNA' analysis, describing differences in RNA levels across conditions for Ribo-seq samples. See https://rdrr.io/bioc/anota2seq/man/anota2seqGetOutput.html for description of output columns.
  - `*.mRNA_abundance.anota2seq.results.tsv`: anota2seq results for the 'mRNA abundance' analysis, describing changes across conditions consistent between total mRNA and translated RNA (RNA-seq and Ribo-seq samples). See https://rdrr.io/bioc/anota2seq/man/anota2seqGetOutput.html for description of output columns.
  - `*.buffering.anota2seq.results.tsv`: anota2seq results for the 'buffering' analysis, describing stable levels of translated RNA (from Ribo-seq samples) across conditions, despite changes in total mRNA. See https://rdrr.io/bioc/anota2seq/man/anota2seqGetOutput.html for description of output columns.
  - `*.translation.anota2seq.results.tsv`: anota2seq results for the 'translation' analysis, describing differences in translation across conditions, being differences in translated RNA levels not explained by total RNA levels. See https://rdrr.io/bioc/anota2seq/man/anota2seqGetOutput.html for description of output columns.
  - `*.fold_change.png`: A fold change plot in PNG format, from anota2seq's anota2seqPlotFC() method.
  - `*.interaction_p_distribution.pdf`: The distribution of p-values and adjusted p-values for the omnibus interaction (both using densities and histograms). The second page of the pdf displays the same plots but for the RVM statistics if RVM is used.
  - `*.residual_distribution_summary.jpeg`: Summary plot for assessing normal distribution of regression residuals.
  - `*.residual_vs_fitted.jpeg`: QC plot showing residuals against fitted values.
  - `*.rvm_fit_for_all_contrasts_group.jpg`: QC plot showing the CDF of variance (theoretical vs empirical), all contrasts.
  - `*.rvm_fit_for_interactions.jpg`: QC plot showing the CDF of variance (theoretical vs empirical), for interactions.
  - `*.rvm_fit_for_omnibus_group.jpg`: QC plot showing the CDF of variance (theoretical vs empirical), for omnibus group.
  - `*.simulated_vs_obt_dfbetas_without_interaction.pdf`: Bar graphs of the frequencies of outlier dfbetas using different dfbetas thresholds.
  - `*.Anota2seqDataSet.rds`: Serialised Anota2seqDataSet object.
  - `*.R_sessionInfo.log`: dump of R SessionInfo

</details>

### deltaTE outputs

When using `--translational_efficiency_method deltate`, the pipeline produces the following outputs:

<details markdown="1">
<summary>Output files</summary>

- `translational_efficiency/deltate`
  - `*.total_mRNA.deltate.results.tsv`: DESeq2 results for RNA-seq analysis, describing differences in total mRNA levels across conditions.
  - `*.translated_mRNA.deltate.results.tsv`: DESeq2 results for Ribo-seq analysis, describing differences in ribosome-protected RNA levels across conditions.
  - `*.translation.deltate.results.tsv`: DESeq2 results for the interaction term, describing changes in translational efficiency across conditions.
  - `*.dtegs.deltate.genes.tsv`: Gene list of all differentially translated genes (DTEGs) with significant changes in translational efficiency.
  - `*.mRNA_abundance.deltate.genes.tsv`: Gene list of genes showing coordinated changes between RNA-seq and Ribo-seq without net translational efficiency changes (equivalent to anota2seq mRNA abundance).
  - `*.translation.deltate.genes.tsv`: Gene list of genes with pure translational regulation - Ribo-seq changes without RNA-seq changes (equivalent to anota2seq translation category).
  - `*.buffering.deltate.genes.tsv`: Gene list of genes with buffering effects where translation dampens RNA changes (equivalent to anota2seq buffering).
  - `*.intensified.deltate.genes.tsv`: Gene list of genes where translation amplifies RNA changes in the same direction (deltaTE-specific category).
  - `*.fold_change.png`: Scatter plot showing RNA-seq vs Ribo-seq log2 fold changes, colored by gene classification (harmonized with anota2seq visualization).
  - `*.interaction_p_distribution.png`: Histogram of interaction term adjusted p-values for assessing translational regulation significance patterns.
  - `*.pca_ribo.png`: PCA plot for Ribo-seq samples.
  - `*.pca_rna.png`: PCA plot for RNA-seq samples.
  - `*.heatmap.png`: Heatmap of top differentially translated genes (DTEGs).
  - `*.DESeqDataSet.rds`: Serialised DESeqDataSet object containing analysis results.
  - `*.R_sessionInfo.log`: R session information for reproducibility.

</details>

### ORF-level DTE outputs

When `--extended_orf_analysis true` is set with `--te_quantification_method plastid_psite`, the pipeline produces two additional output directories alongside the gene-level anota2seq / deltaTE results. See [Translational efficiency / ORF-level differential translation](usage.md#orf-level-differential-translation) for the analysis rationale and the row-independence caveat.

The RNA-seq denominator is quantified against the full reference transcriptome augmented with the novel intergenic transcripts, using the same STAR-alignment then Salmon path as the primary quantification, so ORFs on novel genes keep a host-gene RNA-seq row and are retained in the analysis. Quantifying against the canonical reference alone would leave every novel-gene ORF without a denominator and silently drop it, so only novel ORFs on known genes would survive. Canonical genes keep their full-isoform counts (the one-transcript-per-gene backbone used for ORF calling would undercount multi-isoform genes). The hybrid RNA-seq gene matrices are published under `quantification/salmon_hybrid/` (same Salmon layout as `quantification/salmon/`, filenames prefixed `salmon.merged.hybrid.`).

<details markdown="1">
<summary>Output files</summary>

- `translational_efficiency/orf_level/`
  - `orf_combined_counts.tsv`: Combined ORF x sample count matrix produced by the join step. Rows are ORFs; columns are Ribo-seq samples (per-ORF P-site counts) followed by RNA-seq samples (host gene's count from the hybrid-transcriptome quantification, replicated across all ORFs mapping to that gene). This is the input fed to the selected DTE method (`--translational_efficiency_method`) for the ORF-level fit. With `--orf_te_rna_denominator weighted`, the RNA columns are the f_t-weighted sums of the host gene's transcript counts instead. DOTSeq's DOU groups ORFs by `gene_id` in the catalogue, independently of the gene used here.
  - `orf_transcript_weights.tsv` (with `--orf_te_rna_denominator weighted`): one row per ORF and same-strand transcript of an overlapping gene with f_t > 0: `orf_id`, `gene_id`, `transcript_id`, `orf_length`, `longest_run`, `f_t`.
  - `orf_combined_counts.denominator_qc.tsv` (with `--orf_te_rna_denominator weighted`): one row per ORF: the gene used (`resolved_gene`), the candidate gene with the most NumReads (`gene_mode_gene`; gene mode ranks by length-scaled counts, so it can differ), `n_transcripts` (transcripts with f_t > 0 for weighted ORFs, all transcripts of the gene for `no_overlap` fallbacks), the number of full carriers, `max_f_t`, `host_f_t` (highest f_t among the transcripts the ORF was called on), `fallback_reason` (`none`, `no_overlap`), `dropped_reason` (`none`, `no_mapping`, `no_candidate`) and the number of samples with a zero denominator.
- `translational_efficiency/orf_level/deltate/` (when `--translational_efficiency_method deltate`):
  - `*.translation.deltate.results.tsv`, `*.translated_mRNA.deltate.results.tsv`, `*.total_mRNA.deltate.results.tsv`: deltaTE result tables at ORF resolution (one set per contrast). The first column header is `gene_id` for compatibility with the gene-level path but the rows are ORF ids.
  - `*.dtegs.deltate.genes.tsv` and the four classified ORF lists (`*.mRNA_abundance`, `*.translation`, `*.intensified`, `*.buffering`): ORF ids assigned to each deltaTE category.
  - `*.fold_change.png`, `*.interaction_p_distribution.png`, `*.pca_ribo.png`, `*.pca_rna.png`, `*.heatmap.png` (plus their `.tsv` underlying data files): the same deltaTE diagnostic plots as the gene-level path, computed at ORF resolution.
  - `*.DESeqDataSet.rds`: serialised DESeq2 objects for downstream inspection.
  - `*.R_sessionInfo.log`: R session information for reproducibility.
- `translational_efficiency/orf_level/anota2seq/` (when `--translational_efficiency_method anota2seq`, the default):
  - `*.translated_mRNA.anota2seq.results.tsv`, `*.total_mRNA.anota2seq.results.tsv`, `*.translation.anota2seq.results.tsv`, `*.buffering.anota2seq.results.tsv`, `*.mRNA_abundance.anota2seq.results.tsv`: anota2seq result tables at ORF resolution (one set per contrast); rows are ORF ids.
  - `*.fold_change.png`, `*.interaction_p_distribution.pdf`, `*.residual_distribution_summary.jpeg`, `*.residual_vs_fitted.jpeg`, `*.rvm_fit_for_*.jpg`, `*.simulated_vs_obt_dfbetas_without_interaction.pdf`: anota2seq diagnostic plots, computed at ORF resolution. Inspect the residual and RVM fit plots before interpreting results: per-ORF inputs typically have more sparse rows than per-gene inputs and the QC plots surface any failure of the APV / RVM assumptions.
  - `*.Anota2seqDataSet.rds`: serialised Anota2seqDataSet object.
  - `*.R_sessionInfo.log`: R session information for reproducibility.
- `translational_efficiency/orf_level/dotseq/` (when `--translational_efficiency_method dotseq`):
  - `*.translation.dotseq.results.tsv`: per-ORF differential translation efficiency from DOTSeq's DTE interaction term (DESeq2 + ashr shrinkage); rows are ORF ids. Same biological quantity as the anota2seq / deltate `translation` table at gene resolution.
  - `*.dou.dotseq.results.tsv`: per-ORF Differential ORF Usage (DOU) results, DOTSeq's per-gene beta-binomial GLM modelling changes in Ribo / RNA proportion across an ORF and its sibling ORFs (shrunk with ashr). DOU has no anota2seq / deltate counterpart and answers a different question to DTE: not "does this ORF's translation change?" but "does this ORF gain or lose share of its parent gene's ribosome occupancy?".
  - `*.dou_strategy.dotseq.results.tsv`, `*.dte_strategy.dotseq.results.tsv`: per-condition Ribo-vs-RNA strategy contrasts, when DOTSeq emits them.
  - `*.volcano.png`, `*.composite.png`, `*.venn.png`, `*.heatmap.png`: DOTSeq `plotDOT()` outputs visualising the DOU + DTE joint result space.
  - `*.interaction_p_distribution.png`: histogram of the DTE adjusted p-values.
  - `*.DOTSeqDataSets.rds`: serialised DOTSeqDataSets object containing both DOU and DTE fits.
  - `*.R_sessionInfo.log`: R session information for reproducibility.

</details>

### Fold change plots

Both methods produce fold change plots that visualize the relationship between RNA-seq and Ribo-seq changes. The examples below were generated using the `test_full` profile on the same dataset, allowing direct comparison between methods.

**anota2seq fold change plot:**

![anota2seq - fold change plot](images/fc.png)

The anota2seq fold change plot shows total mRNA log2FC on the X-axis and translated mRNA log2FC on the Y-axis, with genes colored by their regulatory classification. The solid diagonal line represents equal changes in both data types.

_In the test dataset:_ The plot reveals 623 genes with significant translational regulation across several categories:

- **Translation down (357) / up (225)**: Genes showing pure translational regulation without corresponding RNA changes, appearing as vertical deviations from the diagonal
- **mRNA abundance down (16) / up (25)**: Genes with coordinated RNA and Ribo-seq changes, appearing along the diagonal
- **Buffered (mRNA down) (0) / (mRNA up) (0)**: Genes where translation dampens RNA changes (none detected in this dataset)

The predominance of translation-regulated genes (582 of 623) indicates that translational control is the dominant regulatory mechanism in this experimental system.

**deltaTE scatter plot:**

![deltaTE - fold change plot](images/deltate/treatment_vs_control.fold_change.png)

The deltaTE method produces a similar visualization showing total mRNA log2FC (RNA-seq) on the X-axis and translated mRNA log2FC (Ribo-seq) on the Y-axis, with genes colored by their classification. The diagonal dashed line represents equal changes in both data types.

_In the test dataset:_ The plot reveals 1,694 DTEGs across several categories:

- **Translation down (895) / up (710)**: Genes showing translational regulation without corresponding RNA changes, appearing as vertical deviations from the diagonal along the y-axis
- **mRNA abundance down (4) / up (30)**: Genes with coordinated RNA and Ribo-seq changes, appearing along the diagonal
- **Buffering down (14) / up (16)**: Genes where translation dampens RNA changes, appearing below the diagonal
- **Intensified (25)**: Genes where translation amplifies RNA changes, appearing above the diagonal

The striking vertical distribution of points (translation category) demonstrates that translational regulation is the dominant mode of gene expression control in this experimental system, with most changes occurring in Ribo-seq independently of RNA-seq.

### Diagnostic plots

Both methods provide diagnostic plots for quality control and model assessment:

#### anota2seq diagnostic plots

anota2seq produces several QC plots for assessing model fit and statistical assumptions.

**Residual distribution summary:**

![anota2seq - residual distribution summary](images/anota2seq/treated_vs_control.residual_distribution_summary.jpeg)

This plot summarizes the distribution of regression residuals across quantiles of the standard normal distribution. It helps assess whether the residuals follow the expected normal distribution, which is an assumption of the linear model.

_In the test dataset:_ The obtained outlier rate (1.588%) is close to the expected 1%, indicating the model assumptions are reasonably well met.

**Residuals vs fitted values:**

![anota2seq - residuals vs fitted](images/anota2seq/treated_vs_control.residual_vs_fitted.jpeg)

This classic diagnostic plot shows residuals plotted against fitted values. Ideally, residuals should be randomly scattered around zero with constant variance (homoscedasticity).

_In the test dataset:_ The residuals show a characteristic funnel shape with greater spread at lower fitted values, which is typical for count-based expression data. This heteroscedasticity is expected and accounted for by the RVM approach.

**RVM fit for interactions:**

![anota2seq - RVM fit for interactions](images/anota2seq/treated_vs_control.rvm_fit_for_interactions.jpg)

The Random Variance Model (RVM) fit plot shows how well the empirical variance distribution matches the theoretical F-distribution. The left panel shows a Q-Q plot of empirical vs theoretical quantiles, and the right panel shows the cumulative distribution functions with a Kolmogorov-Smirnov test p-value.

_In the test dataset:_ The KS p-value of 4.24e-09 indicates significant deviation from the theoretical distribution, suggesting the variance structure in this dataset differs from standard assumptions. This is not uncommon in real experimental data and the RVM approach helps account for such deviations.

#### deltaTE visualizations

The deltaTE method produces diagnostic plots for quality control and interpretation:

- **Fold change plot**: The main visualization showing RNA-seq vs Ribo-seq log2 fold changes, with genes colored by their deltaTE classification (mRNA_abundance, translation, buffering, intensified). This provides direct visual comparison with anota2seq's equivalent plot.
- **Interaction p-value distribution**: Histogram showing the distribution of adjusted p-values from the DESeq2 interaction term analysis.
- **PCA plots**: Principal component analysis plots for both Ribo-seq and RNA-seq samples to assess sample relationships and identify potential batch effects.
- **Heatmap**: Clustered heatmap of the most significantly regulated genes, showing expression patterns across samples.

**PCA plots:**

![deltaTE - Ribo-seq PCA](images/deltate/treatment_vs_control.pca_ribo.png)

![deltaTE - RNA-seq PCA](images/deltate/treatment_vs_control.pca_rna.png)

PCA plots help assess sample clustering and identify potential batch effects or outliers. In well-designed experiments, samples should cluster primarily by treatment condition rather than technical factors.

_In the test dataset:_ Both PCA plots show clear separation between control (coral) and treated (teal) samples along PC1, which captures 57% of variance for Ribo-seq and 39% for RNA-seq. This indicates that the treatment effect is the dominant source of variation in both data types. The treated samples cluster together on the right side of PC1 in both plots, while control samples are distributed on the left, with one control sample (SRX11780879 in RNA-seq, SRX11780886 in Ribo-seq) showing some separation from other controls along PC2.

**Expression heatmap:**

![deltaTE - Expression heatmap](images/deltate/treatment_vs_control.heatmap.png)

This clustered heatmap shows the expression patterns of the top 50 differentially translated genes (DTEGs) across all samples, with rows representing genes and columns representing samples. The color scale indicates normalized expression levels (Z-scores). Samples are annotated by condition (control/treated) and sequencing type (rnaseq/riboseq).

_In the test dataset:_ The heatmap reveals distinct expression patterns between control and treated samples. Samples cluster hierarchically first by condition (control vs treated), with Ribo-seq control samples on the far left showing predominantly high expression (red), and treated samples showing lower expression (blue/purple) for most genes. The top 50 DTEGs show strong coordinated downregulation in treated samples compared to controls, particularly evident in the Ribo-seq data, reflecting the predominance of translation-down regulation in this dataset.

#### Interpreting deltaTE diagnostic plots

**Interaction p-value distribution:**

![deltaTE - interaction p-value distribution](images/deltate/treatment_vs_control.interaction_p_distribution.png)

This histogram shows the distribution of adjusted p-values from the interaction term in the DESeq2 model, which tests for differences in translational efficiency between conditions. For well-powered experiments with genuine translational regulation:

- You should see a mixture of p-values with enrichment near 0 (significant genes) and relatively uniform distribution across higher p-values
- A completely uniform distribution suggests no translational regulation effects
- Heavy skewing toward 1.0 may indicate underpowered analysis or technical issues

_In the test dataset:_ The distribution shows strong enrichment of small adjusted p-values (large peak near 0), indicating widespread translational regulation in this experimental system. The dashed red line marks the significance threshold (α = 0.05). The analysis identified 1,694 differentially translated genes (DTEGs), with translational regulation being the dominant mode of gene expression control.

The deltaTE approach focuses on the key fold change visualization that directly shows the relationship between RNA and ribosome changes, making it easy to interpret translational regulation patterns. The **intensified** category (genes where translation amplifies RNA changes in the same direction) is unique to deltaTE and provides additional biological insights not available in anota2seq.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools i.e. FastQC, Trim Galore!, SortMeRNA, STAR, RSEM, HISAT2, Salmon, SAMtools, Picard, RSeQC, Qualimap, Preseq and featureCounts. Additionally, various custom content has been added to the report to assess the output of dupRadar, DESeq2 and featureCounts biotypes, and to highlight samples failing a mimimum mapping threshold or those that failed to match the strand-specificity provided in the input samplesheet. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

## Workflow reporting and genomes

### Reference genome files

<details markdown="1">
<summary>Output files</summary>

- `genome/`
  - `*.fa`, `*.gtf`, `*.gff`, `*.bed`, `.tsv`: If the `--save_reference` parameter is provided then all of the genome reference files will be placed in this directory.
  - `*.canonical_agat.longest.gff`, `*.canonical.gtf`: The canonical (one-transcript-per-gene) annotation backbone used by the genome-coordinate ORF callers (Ribo-TISH, Ribotricer), plastid P-site quantification and the translational-efficiency analysis. Only present when `--save_reference` is set and a `--canonical_gtf` was not supplied directly (i.e. derived via AGAT longest-CDS-isoform extraction from `--gtf`).
- `genome/index/`
  - `star/`: Directory containing STAR indices.
  - `hisat2/`: Directory containing HISAT2 indices.
  - `hybrid_star/`: Directory containing the hybrid-reference STAR index.
  - `price/`: Directory containing the PRICE genome index.
- `genome/index_te/`
  - `kallisto/`: Directory containing the kallisto index used for `--te_quantification_method pseudo --pseudo_aligner kallisto`.

</details>

A number of genome-specific files are generated by the pipeline because they are required for the downstream processing of the results. If the `--save_reference` parameter is provided then these will be saved in the `genome/` directory. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build new indices so that you can save them somewhere locally. The index building step can be quite a time-consuming process and it permits their reuse for future runs of the pipeline to save disk space.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
