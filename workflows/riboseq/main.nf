/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS as FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_UMI     } from '../../subworkflows/nf-core/fastq_qc_trim_filter_setstrandedness/main'
include { FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS as FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_NO_UMI  } from '../../subworkflows/nf-core/fastq_qc_trim_filter_setstrandedness/main'
include { FASTQ_EQUALISE_READ_LENGTHS                                                          } from '../../subworkflows/local/fastq_equalise_read_lengths'
include { BAM_DEDUP_UMI                   } from '../../subworkflows/nf-core/bam_dedup_umi'
include { BAM_DEDUP_UMI as BAM_DEDUP_UMI_HYBRID } from '../../subworkflows/nf-core/bam_dedup_umi'
include { FASTQ_ALIGN_STAR                } from '../../subworkflows/nf-core/fastq_align_star'
include { NOVEL_TRANSCRIPT_DISCOVERY      } from '../../subworkflows/local/novel_transcript_discovery'
include { EXTENDED_ORF_SECOND_PASS_ALIGN  } from '../../subworkflows/local/extended_orf_second_pass_align'
include { ORF_CALLER_DISPATCH             } from '../../subworkflows/local/orf_caller_dispatch'
include { COVERAGE_TRACKS                 } from '../../subworkflows/local/coverage_tracks'
include { ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE } from '../../subworkflows/nf-core/orftable_fasta_gtf_buildorfcatalogue/main'
include { QUANTIFY_ORF_PSITE              } from '../../subworkflows/local/quantify_orf_psite'
include { DTE_COUNTS_PREP          } from '../../modules/local/dte_counts_prep'
include { ORF_TRANSCRIPT_WEIGHTS   } from '../../modules/local/orf_transcript_weights'
include { DESEQ2_DELTATE as DESEQ2_DELTATE_ORF } from '../../modules/local/deseq2/deltate'
include { ANOTA2SEQ_ANOTA2SEQRUN as ANOTA2SEQ_ANOTA2SEQRUN_ORF } from '../../modules/nf-core/anota2seq/anota2seqrun'
include { DOTSEQ_DOTSEQ as DOTSEQ_DOTSEQ_ORF } from '../../modules/nf-core/dotseq/dotseq'
include { GAWK as FILTER_COUNTS_CANONICAL                      } from '../../modules/nf-core/gawk'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//
include { MULTIQC                                              } from '../../modules/nf-core/multiqc/main'
include { UMITOOLS_PREPAREFORRSEM as UMITOOLS_PREPAREFORSALMON } from '../../modules/nf-core/umitools/prepareforrsem'
include { ANOTA2SEQ_ANOTA2SEQRUN                               } from '../../modules/nf-core/anota2seq/anota2seqrun'
include { DESEQ2_DELTATE                                       } from '../../modules/local/deseq2/deltate'
include { QUANTIFY_PSEUDO_ALIGNMENT as QUANTIFY_STAR_SALMON    } from '../../subworkflows/nf-core/quantify_pseudo_alignment'
include { QUANTIFY_PSEUDO_ALIGNMENT as QUANTIFY_PSEUDO_TE      } from '../../subworkflows/nf-core/quantify_pseudo_alignment'
include { QUANTIFY_PSEUDO_ALIGNMENT as QUANTIFY_HYBRID_RNA     } from '../../subworkflows/nf-core/quantify_pseudo_alignment'
include { GAWK as BUILD_FULL_HYBRID_GTF                        } from '../../modules/nf-core/gawk'
include { GFFREAD as GFFREAD_FULL_HYBRID                       } from '../../modules/nf-core/gffread'
include { STAR_GENOMEGENERATE as STAR_GENOMEGENERATE_FULL_HYBRID } from '../../modules/nf-core/star/genomegenerate'
include { FASTQ_ALIGN_STAR as FASTQ_ALIGN_STAR_FULL_HYBRID     } from '../../subworkflows/nf-core/fastq_align_star'
include { BAM_DEDUP_UMI as BAM_DEDUP_UMI_HYBRID_RNA            } from '../../subworkflows/nf-core/bam_dedup_umi'
include { RIBOWALTZ                                            } from '../../modules/nf-core/ribowaltz/main'
include { PLASTID_METAGENE_GENERATE                            } from '../../modules/nf-core/plastid/metagene_generate/main'
include { PLASTID_PSITE                                        } from '../../modules/nf-core/plastid/psite/main'
include { PLASTID_MAKE_WIGGLE                                  } from '../../modules/nf-core/plastid/make_wiggle/main'
include { QUANTIFY_INFRAME_PSITE_PLASTID                       } from '../../modules/local/quantify_inframe_psite_plastid'
include { GAWK as GTF_TO_INFRAME_PSITES                        } from '../../modules/nf-core/gawk'
include { GAWK as REPLACE_RIBOSEQ_COUNTS_IN_MATRIX             } from '../../modules/nf-core/gawk'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { paramsSummaryMap         } from 'plugin/nf-schema'
include { samplesheetToList        } from 'plugin/nf-schema'
include { paramsSummaryMultiqc     } from '../../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML   } from '../../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText   } from '../../subworkflows/local/utils_nfcore_riboseq_pipeline'
include { validateInputSamplesheet } from '../../subworkflows/local/utils_nfcore_riboseq_pipeline'
include { resolveSampleUmi         } from '../../subworkflows/local/utils_nfcore_riboseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RIBOSEQ {

    take:
    ch_samplesheet      // channel: path(sample_sheet.csv)
    ch_contrasts_file   // channel: path(contrasts.csv)
    ch_versions         // channel: [ path(versions.yml) ]
    ch_fasta            // channel: path(genome.fasta)
    ch_gtf              // channel: path(genome.gtf)              - full multi-isoform, used for genome-guided alignment
    ch_canonical_gtf    // channel: path(canonical.gtf)           - one-transcript-per-gene backbone for genome-coordinate ORF calling (Ribo-TISH, Ribotricer), plastid P-site quantification, DTE
    ch_fai              // channel: path(genome.fai)
    _ch_chrom_sizes     // channel: path(genome.sizes) - unused; kept for positional signature symmetry with PREPARE_GENOME.out
    ch_transcript_fasta // channel: path(transcript.fasta)
    ch_star_index       // channel: path(star/index/)
    ch_salmon_index       // channel: path(salmon/index/)
    ch_kallisto_index_te  // channel: [ meta, path(kallisto/index/) ] for TE pseudo-alignment
    ch_bbsplit_index      // channel: path(bbsplit/index/)
    ch_rrna_fastas      // channel: path(fasta)
    ch_sortmerna_index  // channel: path(sortmerna/index/)
    ch_bowtie2_index    // channel: path(bowtie2/index/) for rRNA removal

    main:

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        VALIDATE INPUTS
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // Check rRNA databases for sortmerna/bowtie2 (ribodetector doesn't need a database)
    if (params.remove_ribo_rna && params.ribo_removal_tool != 'ribodetector') {
        ch_ribo_db = file(params.ribo_database_manifest)
        if (ch_ribo_db.isEmpty()) {exit 1, "File provided with --ribo_database_manifest is empty: ${ch_ribo_db.getName()}!"}
    } else {
        ch_ribo_db = channel.empty()
    }

    // Check if file with list of fastas is provided when running BBSplit
    if (!params.skip_bbsplit && !params.bbsplit_index && params.bbsplit_fasta_list) {
        ch_bbsplit_fasta_list = file(params.bbsplit_fasta_list)
        if (ch_bbsplit_fasta_list.isEmpty()) {exit 1, "File provided with --bbsplit_fasta_list is empty: ${ch_bbsplit_fasta_list.getName()}!"}
    }

    ch_multiqc_files = channel.empty()

    //
    // Create input channel from input file provided through params.input
    //
    def samplesheet_rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
    def umi_sample_ids = samplesheet_rows
        .findAll { meta, _fastq_1, _fastq_2 -> resolveSampleUmi(meta, params.with_umi) }
        .collect { meta, _fastq_1, _fastq_2 -> meta.id }
        .unique()

    channel
        .fromList(samplesheet_rows)
        .map {
            meta, fastq_1, fastq_2 ->
                if (!fastq_2) {
                    return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                } else {
                    return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                }
        }
        .groupTuple()
        .map { row ->
            validateInputSamplesheet(row, params.with_umi)
        }
        .set { ch_fastq }

    ch_fastq
        .branch { meta, reads ->
            umi: umi_sample_ids.contains(meta.id)
                return [ meta, reads ]
            no_umi: true
                return [ meta, reads ]
        }
        .set { ch_fastq_by_umi }

    //
    // SUBWORKFLOW: preprocess reads for RNA-seq. Includes trimming,
    // contaminant removal, strandedness inference
    //

    // Must also be true when PREPARE_GENOME built the index, or make_salmon_index
    // below would tell the subworkflow to rebuild and discard it.
    salmon_index_available = (params.salmon_index as boolean) || samplesheet_rows.any { meta, _fastq_1, _fastq_2 -> meta.strandedness == 'auto' }

    def make_bowtie2_index = params.remove_ribo_rna && params.ribo_removal_tool in ['bowtie2', 'bowtie2_two_pass']

    def n_paired_end = samplesheet_rows
        .findAll { _meta, _fastq_1, fastq_2 -> fastq_2 }
        .collect { meta, _fastq_1, _fastq_2 -> meta.id }
        .unique()
        .size()
    if (params.remove_ribo_rna && params.ribo_removal_tool == 'bowtie2_two_pass' && n_paired_end) {
        log.warn "--ribo_removal_tool bowtie2_two_pass: the second (short rRNA fragment) pass only applies to single-end reads; ${n_paired_end} paired-end sample(s) will get a single bowtie2 pass."
    }

    FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_UMI (
        ch_fastq_by_umi.umi,                        // ch_reads
        ch_fasta,                                   // ch_fasta
        ch_transcript_fasta,                        // ch_transcript_fasta
        ch_gtf,                                     // ch_gtf
        ch_salmon_index,                            // ch_salmon_index
        ch_sortmerna_index,                         // ch_sortmerna_index
        ch_bowtie2_index,                           // ch_bowtie2_index
        ch_bbsplit_index,                           // ch_bbsplit_index
        ch_rrna_fastas,                             // ch_rrna_fastas
        params.skip_bbsplit,                        // skip_bbsplit
        params.skip_fastqc || params.skip_qc,       // skip_fastqc
        params.skip_trimming,                       // skip_trimming
        params.skip_umi_extract,                    // skip_umi_extract
        params.skip_linting,                        // skip_linting
        !salmon_index_available,                    // make_salmon_index
        false,                                      // make_sortmerna_index
        make_bowtie2_index,                         // make_bowtie2_index
        params.trimmer,                             // trimmer
        params.min_trimmed_reads,                   // min_trimmed_reads
        params.save_trimmed,                        // save_trimmed
        params.fastp_merge,                         // fastp_merge
        params.remove_ribo_rna,                     // remove_ribo_rna
        params.ribo_removal_tool,                   // ribo_removal_tool
        true,                                       // with_umi
        params.umi_discard_read,                    // umi_discard_read
        params.save_merged_fastq,                   // save_merged_fastq
        params.stranded_threshold,                  // stranded_threshold
        params.unstranded_threshold                 // unstranded_threshold
    )

    FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_NO_UMI (
        ch_fastq_by_umi.no_umi,                     // ch_reads
        ch_fasta,                                   // ch_fasta
        ch_transcript_fasta,                        // ch_transcript_fasta
        ch_gtf,                                     // ch_gtf
        ch_salmon_index,                            // ch_salmon_index
        ch_sortmerna_index,                         // ch_sortmerna_index
        ch_bowtie2_index,                           // ch_bowtie2_index
        ch_bbsplit_index,                           // ch_bbsplit_index
        ch_rrna_fastas,                             // ch_rrna_fastas
        params.skip_bbsplit,                        // skip_bbsplit
        params.skip_fastqc || params.skip_qc,       // skip_fastqc
        params.skip_trimming,                       // skip_trimming
        params.skip_umi_extract,                    // skip_umi_extract
        params.skip_linting,                        // skip_linting
        false,                                      // make_salmon_index
        false,                                      // make_sortmerna_index
        make_bowtie2_index,                         // make_bowtie2_index
        params.trimmer,                             // trimmer
        params.min_trimmed_reads,                   // min_trimmed_reads
        params.save_trimmed,                        // save_trimmed
        params.fastp_merge,                         // fastp_merge
        params.remove_ribo_rna,                     // remove_ribo_rna
        params.ribo_removal_tool,                   // ribo_removal_tool
        false,                                      // with_umi
        params.umi_discard_read,                    // umi_discard_read
        params.save_merged_fastq,                   // save_merged_fastq
        params.stranded_threshold,                  // stranded_threshold
        params.unstranded_threshold                 // unstranded_threshold
    )

    FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_UMI.out.multiqc_files
        .mix(FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_NO_UMI.out.multiqc_files)
        .filter { _meta, file -> file.name != 'fail_trimmed_samples_mqc.tsv' }
        .map { _meta, file -> file }
        .set { ch_preprocessing_multiqc }

    FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_UMI.out.trim_read_count
        .mix(FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_NO_UMI.out.trim_read_count)
        .toList()
        .map { trim_read_counts ->
            def failures = trim_read_counts
                .findAll { _meta, num_reads -> num_reads <= params.min_trimmed_reads.toFloat() }
                .collect { meta, num_reads -> "${meta.id}\t${num_reads}" }
            failures ? "Sample\tReads after trimming\n${failures.join('\n')}" : ''
        }
        .collectFile(name: 'fail_trimmed_samples_mqc.tsv')
        .set { ch_fail_trimming_multiqc }

    ch_multiqc_files = ch_multiqc_files
        .mix(ch_preprocessing_multiqc)
        .mix(ch_fail_trimming_multiqc)

    //
    // SUBWORKFLOW: Equalise RNA-seq read lengths to match Ribo-seq read lengths
    //

    // Normalize samplesheet-derived meta fields (convert empty lists to null)
    // Only modify fields that exist in the meta
    ch_reads_preprocessed = FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_UMI.out.reads
        .mix(FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS_NO_UMI.out.reads)
        .map { meta, reads ->
            def updates = [:]
            if (meta.containsKey('trim_length')) {
                updates.trim_length = meta.trim_length instanceof List ? (meta.trim_length ? meta.trim_length[0] : null) : meta.trim_length
            }
            if (meta.containsKey('pair')) {
                updates.pair = meta.pair instanceof List ? (meta.pair ? meta.pair[0] : null) : meta.pair
            }
            return [ meta + updates, reads ]
        }

    ch_reads_for_alignment = ch_reads_preprocessed

    if (params.equalise_read_lengths) {
        FASTQ_EQUALISE_READ_LENGTHS(
            ch_reads_preprocessed,
            params.equalise_read_lengths_target
        )
        ch_reads_for_alignment = FASTQ_EQUALISE_READ_LENGTHS.out.reads
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_EQUALISE_READ_LENGTHS.out.riboseq_stats.collect{ tup -> tup[1] })
    }

    //
    // SUBWORKFLOW: align with STAR, produce both genomic and transcriptomic
    // alignments and run BAM_SORT_STATS_SAMTOOLS for each
    //

    ch_fasta_fai            = ch_fasta.combine(ch_fai).map { fasta, fai -> [ [:], fasta, fai ] }.first()
    ch_transcript_fasta_fai = ch_transcript_fasta.map { fasta -> [ [:], fasta, [] ] }

    FASTQ_ALIGN_STAR(
        ch_reads_for_alignment,
        ch_star_index.map { index -> [ [:], index ] },
        ch_gtf.map { gtf -> [ [:], gtf ] },
        params.star_ignore_sjdbgtf,
        ch_fasta_fai,
        ch_transcript_fasta_fai
    )

    ch_genome_bam              = FASTQ_ALIGN_STAR.out.bam
    ch_genome_bam_index        = FASTQ_ALIGN_STAR.out.index
    ch_transcriptome_bam       = FASTQ_ALIGN_STAR.out.orig_bam_transcript

    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQ_ALIGN_STAR.out.stats
            .filter { meta, _file -> !umi_sample_ids.contains(meta.id) }
            .collect { _meta, file -> file })
        .mix(FASTQ_ALIGN_STAR.out.flagstat
            .filter { meta, _file -> !umi_sample_ids.contains(meta.id) }
            .collect { _meta, file -> file })
        .mix(FASTQ_ALIGN_STAR.out.idxstats
            .filter { meta, _file -> !umi_sample_ids.contains(meta.id) }
            .collect { _meta, file -> file })
        .mix(FASTQ_ALIGN_STAR.out.log_final.collect{ tup -> tup[1] })

    //
    // SUBWORKFLOW: Remove duplicate reads from BAM file based on UMIs
    //

    if (umi_sample_ids) {

        ch_genome_bam_without_umi        = ch_genome_bam.filter { meta, _bam -> !umi_sample_ids.contains(meta.id) }
        ch_genome_bam_index_without_umi  = ch_genome_bam_index.filter { meta, _index -> !umi_sample_ids.contains(meta.id) }
        ch_transcriptome_bam_without_umi = ch_transcriptome_bam.filter { meta, _bam -> !umi_sample_ids.contains(meta.id) }

        BAM_DEDUP_UMI(
            ch_genome_bam
                .filter { meta, _bam -> umi_sample_ids.contains(meta.id) }
                .join(ch_genome_bam_index.filter { meta, _index -> umi_sample_ids.contains(meta.id) }, by: [0]),
            ch_fasta_fai,
            params.umi_dedup_tool,
            params.umitools_dedup_stats,
            ch_transcriptome_bam.filter { meta, _bam -> umi_sample_ids.contains(meta.id) },
            ch_transcript_fasta_fai,
            params.umitools_dedup_primary_only
        )

        ch_genome_bam        = BAM_DEDUP_UMI.out.bam.mix(ch_genome_bam_without_umi)
        ch_transcriptome_bam = BAM_DEDUP_UMI.out.transcriptome_bam.mix(ch_transcriptome_bam_without_umi)
        ch_genome_bam_index  = BAM_DEDUP_UMI.out.index.mix(ch_genome_bam_index_without_umi)

        ch_multiqc_files = ch_multiqc_files
            .mix(BAM_DEDUP_UMI.out.multiqc_files.map { _meta, file -> file })
    }

    //
    // Branch BAMs by sample type so the StringTie path can prefer RNA-seq
    // when available, and so downstream blocks can route Ribo-seq vs RNA-seq
    // independently.
    //
    ch_genome_bam
        .branch { meta, bam ->
            riboseq: meta.sample_type == 'riboseq'
                return [ meta, bam ]
            tiseq: meta.sample_type == 'tiseq'
                return [ meta, bam ]
            rnaseq: meta.sample_type == 'rnaseq'
                return [ meta, bam ]
        }
        .set{
            ch_genome_bam_by_type
        }

    //
    // SUBWORKFLOW: Novel transcript discovery and hybrid GTF construction.
    // When neither StringTie nor a user-supplied novel GTF is configured, the
    // hybrid GTF falls back to the canonical backbone so downstream wiring
    // stays uniform.
    //

    ch_hybrid_gtf = ch_canonical_gtf

    def run_stringtie = !params.skip_stringtie && !params.novel_gtf
    def has_user_novel_gtf = params.novel_gtf as Boolean

    if (run_stringtie) {
        ch_genome_bam_by_type.rnaseq
            .count()
            .subscribe { n ->
                if (n == 0) error "--skip_stringtie false requires RNA-seq BAMs in the samplesheet. For Ribo-seq-only runs, use --novel_gtf with a GTF assembled from a matching RNA-seq experiment."
            }
    }

    if (run_stringtie || has_user_novel_gtf) {
        def ch_strandedness = ch_genome_bam_by_type.rnaseq
            .mix(ch_genome_bam_by_type.riboseq)
            .map { meta, _bam -> meta.strandedness }
            .first()

        NOVEL_TRANSCRIPT_DISCOVERY(
            ch_genome_bam_by_type.rnaseq,
            ch_gtf,
            ch_canonical_gtf,
            has_user_novel_gtf ? params.novel_gtf : null,
            run_stringtie,
            params.gffcompare_class_codes,
            params.rrna_blacklist,
            ch_strandedness
        )

        ch_hybrid_gtf = NOVEL_TRANSCRIPT_DISCOVERY.out.hybrid_gtf.first()
    }

    //
    // Extended ORF discovery: second STAR pass against a hybrid transcriptome.
    // RiboCode requires a transcriptome-coordinate BAM keyed to
    // whichever transcriptome FASTA was used at alignment time. To bring novel
    // intergenic transcripts into RiboCode, we rebuild the transcriptome FASTA
    // from the hybrid GTF and re-align Ribo-seq reads against it.
    //
    // Compute cost: roughly doubles STAR alignment work for Ribo-seq samples.
    // The hybrid transcriptome FASTA and hybrid STAR index are each built once
    // per pipeline run (value channels). The second STAR pass runs only on
    // Ribo-seq samples — RNA-seq and TI-seq are not consumed by RiboCode.
    // riboWaltz stays on the primary reference-transcriptome BAM by design:
    // it's a QC/calibration tool whose frame plots and metaheatmaps are driven
    // by annotated CDS-bearing transcripts. Feeding it CDS-absent novel
    // transcripts would degrade diagnostic plots without any ORF-discovery gain.
    // See docs/usage.md (Extended ORF discovery) for the full rationale.
    //
    def enabled_orf_callers = []
    if (!params.skip_ribotish)   { enabled_orf_callers << 'ribotish' }
    if (!params.skip_ribocode)   { enabled_orf_callers << 'ribocode' }
    if ( params.run_ribotricer)  { enabled_orf_callers << 'ribotricer' }
    if ( params.run_rpbp)        { enabled_orf_callers << 'rpbp' }
    if ( params.run_price)       { enabled_orf_callers << 'price' }

    // Novel transcripts are needed to route hybrid annotation into the callers;
    // the ORF catalogue only needs callers and a GTF.
    def novel_source_configured = !params.skip_stringtie || params.novel_gtf
    def extended_orf_active = params.extended_orf_analysis && novel_source_configured
    def orf_catalogue_active = (params.extended_orf_analysis && enabled_orf_callers) as boolean

    ch_hybrid_transcriptome_bam = channel.empty()

    if (extended_orf_active) {
        EXTENDED_ORF_SECOND_PASS_ALIGN(
            ch_hybrid_gtf,
            ch_fasta,
            ch_reads_for_alignment,
            params.star_ignore_sjdbgtf
        )

        ch_hybrid_transcriptome_bam = EXTENDED_ORF_SECOND_PASS_ALIGN.out.transcriptome_bam
        ch_multiqc_files            = ch_multiqc_files.mix(EXTENDED_ORF_SECOND_PASS_ALIGN.out.multiqc_files)

        // Deduplicate the hybrid transcriptome BAM with the same UMI subworkflow
        // the primary path uses, so RiboCode sees unique molecules rather than
        // PCR duplicates on both annotations. Only the transcriptome BAM is
        // consumed downstream; the genome dedup is run to keep accounting
        // identical to the primary path.
        if (umi_sample_ids) {
            ch_hybrid_transcriptome_bam_without_umi = EXTENDED_ORF_SECOND_PASS_ALIGN.out.transcriptome_bam
                .filter { meta, _bam -> !umi_sample_ids.contains(meta.id) }

            BAM_DEDUP_UMI_HYBRID(
                EXTENDED_ORF_SECOND_PASS_ALIGN.out.genome_bam
                    .filter { meta, _bam -> umi_sample_ids.contains(meta.id) }
                    .join(EXTENDED_ORF_SECOND_PASS_ALIGN.out.genome_bai.filter { meta, _index -> umi_sample_ids.contains(meta.id) }, by: [0]),
                ch_fasta_fai,
                params.umi_dedup_tool,
                params.umitools_dedup_stats,
                EXTENDED_ORF_SECOND_PASS_ALIGN.out.transcriptome_bam.filter { meta, _bam -> umi_sample_ids.contains(meta.id) },
                EXTENDED_ORF_SECOND_PASS_ALIGN.out.transcript_fasta.map { fasta -> [ [:], fasta, [] ] },
                params.umitools_dedup_primary_only
            )
            ch_hybrid_transcriptome_bam = BAM_DEDUP_UMI_HYBRID.out.transcriptome_bam
                .mix(ch_hybrid_transcriptome_bam_without_umi)
        }
    }

    //
    // SUBWORKFLOW: Generate strand-aware genome coverage tracks (bigWig).
    //

    if (!params.skip_coverage_tracks) {
        COVERAGE_TRACKS(
            ch_genome_bam,
            ch_genome_bam_index,
            ch_fai
        )
    }

    //
    // SUBWORKFLOW: Conditional ORF-caller dispatch (Ribo-TISH, Ribotricer,
    // RiboCode). Routes the genome-BAM callers to the hybrid annotation when
    // extended-ORF analysis is active, canonical otherwise.
    //

    ch_bams_for_analysis = ch_genome_bam_by_type.riboseq.join(ch_genome_bam_index)

    // Full reference with the novel transcripts appended: a superset of every
    // annotation the ORF callers are given, the annotation Rp-Bp and PRICE run
    // against directly, and the reference the ORF-level DTE RNA denominator is
    // quantified against.
    ch_full_hybrid_gtf = channel.empty()
    if (extended_orf_active || orf_catalogue_active) {
        BUILD_FULL_HYBRID_GTF(
            ch_gtf.combine(ch_hybrid_gtf).map { gtf, hybrid -> [ [id: 'full_hybrid_reference'], [ gtf, hybrid ], 'gtf' ] },
            file("${projectDir}/assets/build_full_hybrid_gtf.awk"),
            false
        )
        ch_full_hybrid_gtf = BUILD_FULL_HYBRID_GTF.out.output.map { _meta, gtf -> gtf }.first()
    }

    ORF_CALLER_DISPATCH(
        ch_bams_for_analysis,
        ch_transcriptome_bam,
        ch_hybrid_transcriptome_bam,
        ch_fasta,
        ch_canonical_gtf,
        ch_hybrid_gtf,
        ch_gtf,
        ch_full_hybrid_gtf,
        extended_orf_active
    )
    ch_versions      = ch_versions.mix(ORF_CALLER_DISPATCH.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(ORF_CALLER_DISPATCH.out.multiqc_files)

    //
    // Cross-sample ORF catalogue. Built once per pipeline run
    // when extended-ORF analysis is enabled AND at least one ORF caller ran.
    // The catalogue normalises each caller's per-sample output into a unified
    // BED12, merges by clustering strategy (transcript-anchored for annotated
    // CDS and UTR-resident ORFs, reciprocal overlap for novel intergenic), and
    // emits the merged BED12 + sidecar TSV + ORF-to-gene mapping + AA FASTA.
    //
    if (orf_catalogue_active) {
        ch_orf_tables = ORF_CALLER_DISPATCH.out.ribotish_predictions  .map { meta, f -> [ meta, f, 'ribotish'   ] }
            .mix(ORF_CALLER_DISPATCH.out.ribocode_predictions         .map { meta, f -> [ meta, f, 'ribocode'   ] })
            .mix(ORF_CALLER_DISPATCH.out.ribotricer_predictions       .map { meta, f -> [ meta, f, 'ribotricer' ] })
            .mix(ORF_CALLER_DISPATCH.out.rpbp_predictions             .map { meta, f -> [ meta, f, 'rpbp'       ] })
            .mix(ORF_CALLER_DISPATCH.out.price_predictions            .map { meta, f -> [ meta, f, 'price'      ] })

        ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE(
            ch_orf_tables,
            ch_fasta          .map { fasta -> [ [id: 'reference'], fasta ] },
            ch_full_hybrid_gtf.map { gtf   -> [ [id: 'reference'], gtf   ] },
            ORF_CALLER_DISPATCH.out.rpbp_labels,
            !params.skip_orf_collapse
        )
        ch_multiqc_files = ch_multiqc_files.mix(ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.multiqc.collect{ tup -> tup[1] }.ifEmpty([]))
    }

    //
    // Get P-sites and P-site diagnostics with riboWaltz
    //

    // Keep only riboseq transcriptome BAMs for riboWaltz
    ch_transcriptome_bam
        .branch { meta, bam ->
            riboseq: meta.sample_type == 'riboseq'
                return [ meta, bam ]
            tiseq: meta.sample_type == 'tiseq'
                return [ meta, bam ]
            rnaseq: meta.sample_type == 'rnaseq'
                return [ meta, bam ]
        }
        .set { ch_transcriptome_bam_by_type }

    if (!params.skip_ribowaltz) {
        RIBOWALTZ(
            ch_transcriptome_bam_by_type.riboseq,
            ch_gtf.map { gtf -> [ [:], gtf ] },
            ch_fasta.map { fasta -> [ [:], fasta ] })

        ch_versions = ch_versions.mix(RIBOWALTZ.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(RIBOWALTZ.out.ribowaltz_qc_data.collect{ tup -> tup[1] }.ifEmpty([]))
    }

    // ORF-level count matrix; populated below when extended ORF analysis is
    // active and plastid is enabled. Consumed by the downstream DTE step.
    ch_orf_count_matrix = channel.empty()

    if (!params.skip_plastid) {

        PLASTID_METAGENE_GENERATE(ch_canonical_gtf.map { gtf -> [ [:], gtf ] })
        ch_versions = ch_versions.mix(PLASTID_METAGENE_GENERATE.out.versions)

        PLASTID_PSITE(
            ch_bams_for_analysis,
            PLASTID_METAGENE_GENERATE.out.rois_txt
        )
        ch_versions = ch_versions.mix(PLASTID_PSITE.out.versions)

        PLASTID_MAKE_WIGGLE(
            ch_bams_for_analysis.join(PLASTID_PSITE.out.p_offsets, by: [0]),
            "fiveprime_variable"
        )
        ch_versions = ch_versions.mix(PLASTID_MAKE_WIGGLE.out.versions)

        //
        // Per-ORF P-site quantification. Runs additively to the
        // gene-level QUANTIFY_INFRAME_PSITE_PLASTID path. Gated on the same
        // predicate as ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE so it only fires when the
        // catalogue exists.
        //
        if (orf_catalogue_active) {
            ch_orf_psite_tracks = PLASTID_MAKE_WIGGLE.out.tracks
                .map { meta, tracks -> [ meta, tracks[0], tracks[1] ] }

            QUANTIFY_ORF_PSITE (
                ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.catalogue_bed12,
                ch_orf_psite_tracks
            )
            ch_versions         = ch_versions.mix(QUANTIFY_ORF_PSITE.out.versions)
            ch_orf_count_matrix = QUANTIFY_ORF_PSITE.out.orf_count_matrix
        }

    }

    //
    // SUBWORKFLOW: Count reads from BAM alignments using Salmon
    //

    // Salmon transcriptome quantification uses the full GTF: tx2gene must match
    // the transcript fasta the Salmon index was built against.
    QUANTIFY_STAR_SALMON (
        ch_samplesheet.map { ss -> [ [:], ss ] },
        ch_transcriptome_bam,
        [],
        ch_transcript_fasta,
        ch_gtf,
        params.gtf_group_features,
        params.gtf_extra_attributes,
        'salmon',
        true,
        params.salmon_quant_libtype ?: '',
        null,
        null,
        false
    )
    ch_multiqc_files = ch_multiqc_files.mix(QUANTIFY_STAR_SALMON.out.multiqc.collect{ tup -> tup[1] }.ifEmpty([]))

    //
    // SUBWORKFLOW: Pseudo-alignment quantification for TE analysis (when enabled)
    // Quantifies reads directly against a lower k-mer index optimised for short Ribo-seq reads
    //

    ch_te_counts = QUANTIFY_STAR_SALMON.out.counts_gene_length_scaled  // Default: use alignment-based counts

    if (params.te_quantification_method == 'pseudo' && ch_contrasts_file) {
        // Filter reads to only riboseq and rnaseq for TE pseudo-alignment
        ch_reads_for_te = ch_reads_for_alignment
            .filter { meta, _reads -> meta.sample_type in ['riboseq', 'rnaseq'] }

        def ch_pseudo_index_te = params.pseudo_aligner == 'kallisto' ? ch_kallisto_index_te : ch_salmon_index

        QUANTIFY_PSEUDO_TE (
            ch_samplesheet.map { ss -> [ [:], ss ] },
            ch_reads_for_te,
            ch_pseudo_index_te,
            ch_transcript_fasta,
            ch_gtf,
            params.gtf_group_features,
            params.gtf_extra_attributes,
            params.pseudo_aligner,
            false,  // alignment_mode = false (pseudo-alignment from reads)
            params.salmon_quant_libtype ?: '',
            params.kallisto_quant_fraglen,
            params.kallisto_quant_fraglen_sd,
            false
        )
        ch_multiqc_files = ch_multiqc_files.mix(QUANTIFY_PSEUDO_TE.out.multiqc.collect{ tup -> tup[1] }.ifEmpty([]))
        ch_te_counts = QUANTIFY_PSEUDO_TE.out.counts_gene_length_scaled
    }

    if (params.te_quantification_method == 'plastid_psite' && !params.skip_plastid) {
        // Convert GTF CDS segments to in-frame p-site positions
        GTF_TO_INFRAME_PSITES(
            ch_canonical_gtf.map { gtf -> [ [id: gtf.baseName, feature: 'gene'], gtf, 'bed' ] },
            file("${projectDir}/bin/gtf_to_inframe_psites.awk"),
            false
        )

        ch_inframe_psites = GTF_TO_INFRAME_PSITES.out.output

        // Run p-site quantification per sample
        ch_psite_tracks = PLASTID_MAKE_WIGGLE.out.tracks
            .map { meta, tracks -> [meta, tracks[0], tracks[1]] }

        QUANTIFY_INFRAME_PSITE_PLASTID(
            ch_psite_tracks,
            ch_inframe_psites
        )

        // Merge per-sample p-site counts into a single file
        ch_psite_counts_merged = QUANTIFY_INFRAME_PSITE_PLASTID.out.counts
            .collectFile(name: 'gene_inframe_psite_counts.tsv') { _meta, file -> file }
            .map { file -> [ [:], file ] }

        REPLACE_RIBOSEQ_COUNTS_IN_MATRIX(
            ch_psite_counts_merged
                .combine(QUANTIFY_STAR_SALMON.out.counts_gene_length_scaled.map{ _meta, counts -> counts })
                .map { meta, psite_counts, salmon_counts -> [meta, [psite_counts, salmon_counts], 'tsv'] },
            file("${projectDir}/bin/replace_riboseq_counts_in_matrix.awk"),
            false
        )
        ch_te_counts = REPLACE_RIBOSEQ_COUNTS_IN_MATRIX.out.output
        ch_versions = ch_versions.mix(QUANTIFY_INFRAME_PSITE_PLASTID.out.versions)
    }

    //
    // Do a translational efficiency analysis where contrasts are supplied
    //

    if (ch_contrasts_file){

        // GTF first, counts second: the awk script uses the FNR==NR idiom
        // to build the gene_id keep-set from the first file (the GTF) before
        // streaming the second (the counts TSV) and emitting matched rows.
        ch_filter_counts_in = ch_te_counts
            .combine(ch_canonical_gtf)
            .map { meta, counts, gtf -> [ meta, [ gtf, counts ], 'tsv' ] }

        FILTER_COUNTS_CANONICAL(
            ch_filter_counts_in,
            file("${projectDir}/assets/filter_counts_canonical.awk"),
            false
        )
        ch_te_counts = FILTER_COUNTS_CANONICAL.out.output

        ch_contrasts = ch_contrasts_file
            .splitCsv ( header:true, sep:',' )
            .map{ row -> [row, row.variable, row.reference, row.target]}

        ch_samplesheet_matrix = ch_te_counts
            .combine(ch_samplesheet)
            .map{ tup -> [tup[0], tup[2], tup[1]]}
            .first()

        // --translational_efficiency_method accepts a comma-separated list; each
        // selected method runs independently (outputs are disambiguated by
        // subfolder and file name), so several can be produced in one run.
        def te_methods = params.translational_efficiency_method.tokenize(',')*.trim()

        if ('anota2seq' in te_methods) {
            ANOTA2SEQ_ANOTA2SEQRUN(
                ch_contrasts,
                ch_samplesheet_matrix
            )
        }

        if ('deltate' in te_methods) {
            DESEQ2_DELTATE(
                ch_contrasts,
                ch_samplesheet_matrix
            )
        }

        if (orf_catalogue_active && !params.skip_plastid) {
            // ORF-level DTE needs a host-gene RNA denominator. Novel genes have no
            // row in the primary Salmon matrix, so with a novel source present the
            // RNA-seq reads are requantified against the full reference plus novel
            // transcripts. Without one there are no novel genes, so the primary
            // matrix already covers every host gene and is reused directly.
            if (extended_orf_active) {
                GFFREAD_FULL_HYBRID(
                    BUILD_FULL_HYBRID_GTF.out.output,
                    ch_fasta
                )
                ch_full_hybrid_transcript_fasta = GFFREAD_FULL_HYBRID.out.gffread_fasta.map { _meta, fasta -> fasta }.first()

                STAR_GENOMEGENERATE_FULL_HYBRID(
                    ch_fasta.map { fasta -> [ [id: 'full_hybrid_reference'], fasta ] },
                    BUILD_FULL_HYBRID_GTF.out.output.map { _meta, gtf -> [ [id: 'full_hybrid_reference'], gtf ] }
                )

                ch_rnaseq_reads = ch_reads_for_alignment.filter { meta, _reads -> meta.sample_type == 'rnaseq' }

                FASTQ_ALIGN_STAR_FULL_HYBRID(
                    ch_rnaseq_reads,
                    STAR_GENOMEGENERATE_FULL_HYBRID.out.index.map { _meta, index -> [ [:], index ] }.first(),
                    ch_full_hybrid_gtf.map { gtf -> [ [:], gtf ] },
                    params.star_ignore_sjdbgtf,
                    ch_fasta_fai,
                    ch_full_hybrid_transcript_fasta.map { fasta -> [ [:], fasta, [] ] }
                )

                ch_full_hybrid_transcriptome_bam = FASTQ_ALIGN_STAR_FULL_HYBRID.out.orig_bam_transcript

                if (umi_sample_ids) {
                    ch_full_hybrid_transcriptome_bam_without_umi = FASTQ_ALIGN_STAR_FULL_HYBRID.out.orig_bam_transcript
                        .filter { meta, _bam -> !umi_sample_ids.contains(meta.id) }

                    BAM_DEDUP_UMI_HYBRID_RNA(
                        FASTQ_ALIGN_STAR_FULL_HYBRID.out.bam
                            .filter { meta, _bam -> umi_sample_ids.contains(meta.id) }
                            .join(FASTQ_ALIGN_STAR_FULL_HYBRID.out.index.filter { meta, _index -> umi_sample_ids.contains(meta.id) }, by: [0]),
                        ch_fasta_fai,
                        params.umi_dedup_tool,
                        params.umitools_dedup_stats,
                        FASTQ_ALIGN_STAR_FULL_HYBRID.out.orig_bam_transcript.filter { meta, _bam -> umi_sample_ids.contains(meta.id) },
                        ch_full_hybrid_transcript_fasta.map { fasta -> [ [:], fasta, [] ] },
                        params.umitools_dedup_primary_only
                    )
                    ch_full_hybrid_transcriptome_bam = BAM_DEDUP_UMI_HYBRID_RNA.out.transcriptome_bam
                        .mix(ch_full_hybrid_transcriptome_bam_without_umi)
                }

                QUANTIFY_HYBRID_RNA(
                    ch_samplesheet.map { ss -> [ [:], ss ] },
                    ch_full_hybrid_transcriptome_bam,
                    [],
                    ch_full_hybrid_transcript_fasta,
                    ch_full_hybrid_gtf,
                    params.gtf_group_features,
                    params.gtf_extra_attributes,
                    'salmon',
                    true,
                    params.salmon_quant_libtype ?: '',
                    null,
                    null,
                    false
                )

                ch_orf_dte_rna_counts = QUANTIFY_HYBRID_RNA.out.counts_gene_length_scaled
                ch_orf_dte_rna_tx     = QUANTIFY_HYBRID_RNA.out.counts_transcript
                ch_orf_dte_gtf        = ch_full_hybrid_gtf
            }
            else {
                // DTE_COUNTS_PREP drops the Ribo-seq columns it carries.
                ch_orf_dte_rna_counts = QUANTIFY_STAR_SALMON.out.counts_gene_length_scaled
                ch_orf_dte_rna_tx     = QUANTIFY_STAR_SALMON.out.counts_transcript
                ch_orf_dte_gtf        = ch_gtf
            }

            // The weighted denominator needs transcript counts and per-transcript ORF weights.
            if (params.orf_te_rna_denominator == 'weighted') {
                ORF_TRANSCRIPT_WEIGHTS(
                    ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.catalogue_bed12
                        .combine(ch_orf_dte_gtf)
                )
                ch_dte_counts_input = ch_orf_count_matrix
                    .combine(ch_orf_dte_rna_tx.map { _meta, counts -> counts })
                    .combine(ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.orf_to_gene_tsv.map { _meta, tsv -> tsv })
                    .combine(ORF_TRANSCRIPT_WEIGHTS.out.weights.map { _meta, tsv -> tsv })
                    .map { meta, ribo, rna, o2g, weights -> [ meta, ribo, rna, o2g, weights ] }
            }
            else {
                ch_dte_counts_input = ch_orf_count_matrix
                    .combine(ch_orf_dte_rna_counts.map { _meta, counts -> counts })
                    .combine(ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.orf_to_gene_tsv.map { _meta, tsv -> tsv })
                    .map { meta, ribo, rna, o2g -> [ meta, ribo, rna, o2g, [] ] }
            }

            DTE_COUNTS_PREP(ch_dte_counts_input)

            ch_orf_samplesheet_matrix = DTE_COUNTS_PREP.out.counts
                .combine(ch_samplesheet)
                .map { meta, counts, samplesheet -> [ meta, samplesheet, counts ] }
                .first()

            if ('anota2seq' in te_methods) {
                ANOTA2SEQ_ANOTA2SEQRUN_ORF(
                    ch_contrasts,
                    ch_orf_samplesheet_matrix
                )
            }

            if ('deltate' in te_methods) {
                DESEQ2_DELTATE_ORF(
                    ch_contrasts,
                    ch_orf_samplesheet_matrix
                )
            }

            if ('dotseq' in te_methods) {
                ch_dotseq_input = DTE_COUNTS_PREP.out.counts
                    .combine(ch_samplesheet)
                    .combine(ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE.out.catalogue_tsv.map { _meta, tsv -> tsv })
                    .map { meta, counts, samplesheet, annotation -> [ meta, samplesheet, counts, annotation ] }
                    .first()

                DOTSEQ_DOTSEQ_ORF(
                    ch_contrasts,
                    ch_dotseq_input
                )
            }
        }
    }

    //
    // Collate and save software versions
    // Combines traditional versions.yml files with versions emitted via topic channels
    //
    def topic_versions = channel.topic('versions')
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by: 0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    ch_versions = ch_versions.filter{ v -> v != null}

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(storeDir: "${params.outdir}/pipeline_info", name: 'nf_core_riboseq_software_mqc_versions.yml', sort: true, newLine: true)
        .set { ch_collated_versions }

    //
    // MODULE: MultiQC
    //
    if (!params.skip_multiqc) {
        summary_params                        = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        ch_workflow_summary                   = channel.value(paramsSummaryMultiqc(summary_params))
        ch_multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
        ch_methods_description                = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
        ch_multiqc_files                      = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        ch_multiqc_files                      = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files                      = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

        ch_name_replacements = ch_fastq
            .map{ meta, reads ->
                def name1 = file(reads[0][0]).simpleName + "\t" + meta.id + '_1'
                def fastqcnames = meta.id + "_raw\t" + meta.id + "\n" + meta.id + "_trimmed\t" + meta.id
                if (reads[0][1] ){
                    def name2 = file(reads[0][1]).simpleName + "\t" + meta.id + '_2'
                    def fastqcnames1 = meta.id + "_raw_1\t" + meta.id + "_1\n" + meta.id + "_trimmed_1\t" + meta.id + "_1"
                    def fastqcnames2 = meta.id + "_raw_2\t" + meta.id + "_2\n" + meta.id + "_trimmed_2\t" + meta.id + "_2"
                    return [ name1, name2, fastqcnames1, fastqcnames2 ]
                } else{
                    return [ name1, fastqcnames ]
                }
            }
            .flatten()
            .collectFile(name: 'name_replacement.txt', newLine: true)

        MULTIQC(
            ch_multiqc_files.flatten().collect()
                .combine(ch_name_replacements)
                .map { args ->
                    def replace_names = args[-1]
                    def files = args[0..-2]
                    def mqc_config = params.multiqc_config
                        ? file(params.multiqc_config, checkIfExists: true)
                        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)
                    [
                        [id: 'riboseq'],
                        files,
                        mqc_config,
                        params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                        replace_names,
                        [],
                    ]
                }
        )
    ch_multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    } else {
        ch_multiqc_report = channel.empty()
    }

    emit:
    multiqc_report   = ch_multiqc_report   // channel: /path/to/multiqc_report.html
    versions         = ch_versions         // channel: [ path(versions.yml) ]
    hybrid_gtf       = ch_hybrid_gtf       // channel: path(hybrid_reference.gtf) - canonical + filtered novel; equals canonical when no novel source is configured
    orf_count_matrix = ch_orf_count_matrix // channel: [ meta, orf_psite_counts.tsv ] - per-ORF P-site count matrix; empty unless --extended_orf_analysis, a caller and plastid are all active
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
