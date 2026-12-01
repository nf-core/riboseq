//
// Uncompress and prepare reference genome files
//

include { GUNZIP as GUNZIP_FASTA            } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_GTF              } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_CANONICAL_GTF    } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_GFF              } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_GENE_BED         } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_TRANSCRIPT_FASTA } from '../../../modules/nf-core/gunzip'
include { GUNZIP as GUNZIP_ADDITIONAL_FASTA } from '../../../modules/nf-core/gunzip'

include { UNTAR as UNTAR_BBSPLIT_INDEX      } from '../../../modules/nf-core/untar'
include { UNTAR as UNTAR_SORTMERNA_INDEX    } from '../../../modules/nf-core/untar'
include { UNTAR as UNTAR_STAR_INDEX         } from '../../../modules/nf-core/untar'
include { UNTAR as UNTAR_SALMON_INDEX       } from '../../../modules/nf-core/untar'

include { CUSTOM_CATADDITIONALFASTA         } from '../../../modules/nf-core/custom/catadditionalfasta'
include { SAMTOOLS_FAIDX                    } from '../../../modules/nf-core/samtools/faidx'
include { GFFREAD                           } from '../../../modules/nf-core/gffread'
include { GFFREAD as GFFREAD_CANONICAL      } from '../../../modules/nf-core/gffread'
include { AGAT_SPKEEPLONGESTISOFORM         } from '../../../modules/nf-core/agat/spkeeplongestisoform'
include { BBMAP_BBSPLIT                     } from '../../../modules/nf-core/bbmap/bbsplit'
include { SORTMERNA as SORTMERNA_INDEX      } from '../../../modules/nf-core/sortmerna'
include { STAR_GENOMEGENERATE               } from '../../../modules/nf-core/star/genomegenerate'
include { SALMON_INDEX                      } from '../../../modules/nf-core/salmon/index'
include { KALLISTO_INDEX as KALLISTO_INDEX_TE  } from '../../../modules/nf-core/kallisto/index'
include { RSEM_PREPAREREFERENCE as RSEM_PREPAREREFERENCE_GENOME } from '../../../modules/nf-core/rsem/preparereference'
include { RSEM_PREPAREREFERENCE as MAKE_TRANSCRIPTS_FASTA       } from '../../../modules/nf-core/rsem/preparereference'

include { PREPROCESS_TRANSCRIPTS_FASTA_GENCODE } from '../../../modules/local/preprocess_transcripts_fasta_gencode'
include { CUSTOM_GTFFILTER                     } from '../../../modules/nf-core/custom/gtffilter/main'
include { STAR_GENOMEGENERATE_IGENOMES         } from '../../../modules/local/star_genomegenerate_igenomes'

workflow PREPARE_GENOME {
    take:
    fasta                    //      file: /path/to/genome.fasta
    gtf                      //      file: /path/to/genome.gtf
    gff                      //      file: /path/to/genome.gff
    additional_fasta         //      file: /path/to/additional.fasta
    transcript_fasta         //      file: /path/to/transcript.fasta
    bbsplit_fasta_list       //      file: /path/to/bbsplit_fasta_list.txt
    sortmerna_fasta_list     //      file: /path/to/sortmerna_fasta_list.txt
    star_index               // directory: /path/to/star/index/
    salmon_index             // directory: /path/to/salmon/index/
    kallisto_index           //      file: /path/to/kallisto.idx
    bbsplit_index            // directory: /path/to/rsem/index/
    sortmerna_index          // directory: /path/to/sortmerna/index/
    gencode                  //   boolean: whether the genome is from GENCODE
    aligner                  //    string: Specifies the alignment algorithm to use - available options are 'star'
    skip_gtf_filter          //   boolean: Skip filtering of GTF for valid scaffolds and/ or transcript IDs
    skip_bbsplit             //   boolean: Skip BBSplit for removal of non-reference genome reads
    skip_sortmerna           //   boolean: Skip sortmerna for removal of non-reference genome reads
    ribo_removal_tool        //    string: Tool for rRNA removal ('sortmerna', 'bowtie2', 'bowtie2_two_pass' or 'ribodetector')
    pseudo_aligner           //    string: Pseudo-aligner used for TE quantification ('salmon' or 'kallisto')
    build_te_pseudo_index    //   boolean: Build the pseudo-aligner index for TE quantification
    build_salmon_index_for_strandedness // boolean: Build a Salmon index for automatic strandedness detection
    canonical_gtf            //      file: /path/to/canonical.gtf (one-transcript-per-gene backbone; null to derive)

    main:
    ch_versions = channel.empty()

    //
    // Uncompress genome fasta file if required
    //
    if (fasta.endsWith('.gz')) {
        ch_fasta    = GUNZIP_FASTA ( [ [:], fasta ] ).gunzip.map { tup -> tup[1] }
    } else {
        ch_fasta = channel.value(file(fasta))
    }

    //
    // Uncompress GTF annotation file or create from GFF3 if required
    //
    if (gtf || gff) {
        if (gtf) {
            if (gtf.endsWith('.gz')) {
                ch_gtf      = GUNZIP_GTF ( [ [:], gtf ] ).gunzip.map { tup -> tup[1] }
            } else {
                ch_gtf = channel.value(file(gtf))
            }
        } else if (gff) {
            def ch_gff
            if (gff.endsWith('.gz')) {
                ch_gff = GUNZIP_GFF ( [ [:], gff ] ).gunzip
            } else {
                ch_gff = channel.value(file(gff)).map { item -> [ [:], item ] }
            }
            ch_gtf = GFFREAD ( ch_gff, [] ).gtf.map { tup -> tup[1] }
        }

        // Determine whether to filter the GTF or not
        def filter_gtf = (aligner || !transcript_fasta) && !skip_gtf_filter
        if (filter_gtf) {
            CUSTOM_GTFFILTER (
                ch_gtf.map   { g -> [ [ id: 'reference' ], g ] },
                ch_fasta.map { f -> [ [ id: 'reference' ], f ] }
            )
            ch_gtf      = CUSTOM_GTFFILTER.out.gtf.map { _meta, g -> g }
            ch_versions = ch_versions.mix(CUSTOM_GTFFILTER.out.versions)
        }
    }

    //
    // Uncompress additional fasta file and concatenate with reference fasta and gtf files
    //
    def biotype = gencode ? "gene_type" : "gene_biotype"
    if (additional_fasta) {
        if (additional_fasta.endsWith('.gz')) {
            ch_add_fasta = GUNZIP_ADDITIONAL_FASTA ( [ [:], additional_fasta ] ).gunzip.map { tup -> tup[1] }
        } else {
            ch_add_fasta = channel.value(file(additional_fasta))
        }

        CUSTOM_CATADDITIONALFASTA(
            ch_fasta.combine(ch_gtf).map{ fa, gt -> [[:], fa, gt] },
            ch_add_fasta.map{ fa -> [[:], fa] },
            biotype
        )
        ch_fasta    = CUSTOM_CATADDITIONALFASTA.out.fasta.map{ tup -> tup[1] }.first()
        ch_gtf      = CUSTOM_CATADDITIONALFASTA.out.gtf.map{ tup -> tup[1] }.first()
        ch_versions = ch_versions.mix(CUSTOM_CATADDITIONALFASTA.out.versions)
    }

    //
    // Build the canonical (one-transcript-per-gene) annotation backbone used by
    // ORF callers, riboWaltz, plastid P-site quantification and DTE. The full
    // multi-isoform `ch_gtf` is still used for genome-guided alignment.
    //
    ch_canonical_gtf = ch_gtf
    if (canonical_gtf) {
        if (canonical_gtf.endsWith('.gz')) {
            ch_canonical_gtf = GUNZIP_CANONICAL_GTF ( [ [:], canonical_gtf ] ).gunzip.map { tup -> tup[1] }
        } else {
            ch_canonical_gtf = channel.value(file(canonical_gtf))
        }
    } else if (gtf || gff) {
        // No explicit canonical GTF: derive longest-isoform per gene with AGAT.
        // Versions are emitted via the `versions` topic channel and collected
        // workflow-wide; no explicit mix into ch_versions required.
        AGAT_SPKEEPLONGESTISOFORM (
            ch_gtf.map { gtf_file -> [ [id: gtf_file.baseName], gtf_file ] },
            []
        )
        GFFREAD_CANONICAL (
            AGAT_SPKEEPLONGESTISOFORM.out.gff,
            []
        )
        ch_canonical_gtf = GFFREAD_CANONICAL.out.gtf.map { tup -> tup[1] }
    }

    //
    // Uncompress transcript fasta file / create if required
    //
    if (transcript_fasta) {
        if (transcript_fasta.endsWith('.gz')) {
            ch_transcript_fasta = GUNZIP_TRANSCRIPT_FASTA ( [ [:], transcript_fasta ] ).gunzip.map { tup -> tup[1] }
        } else {
            ch_transcript_fasta = channel.value(file(transcript_fasta))
        }
        if (gencode) {
            PREPROCESS_TRANSCRIPTS_FASTA_GENCODE ( ch_transcript_fasta )
            ch_transcript_fasta = PREPROCESS_TRANSCRIPTS_FASTA_GENCODE.out.fasta
            ch_versions         = ch_versions.mix(PREPROCESS_TRANSCRIPTS_FASTA_GENCODE.out.versions)
        }
    } else {
        ch_transcript_fasta = MAKE_TRANSCRIPTS_FASTA ( ch_fasta, ch_gtf ).transcript_fasta
    }

    //
    // Create chromosome sizes file
    //
    SAMTOOLS_FAIDX ( ch_fasta.map { fasta_file -> [ [:], fasta_file, [] ] }, true )
    ch_fai         = SAMTOOLS_FAIDX.out.fai.map { tup -> tup[1] }
    ch_chrom_sizes = SAMTOOLS_FAIDX.out.sizes.map { tup -> tup[1] }
    //
    // Get list of indices that need to be created
    //
    def prepare_tool_indices = []
    if (!skip_bbsplit) { prepare_tool_indices << 'bbsplit' }
    if (!skip_sortmerna) { prepare_tool_indices << 'sortmerna' }
    prepare_tool_indices << aligner

    //
    // Uncompress BBSplit index or generate from scratch if required
    //
    ch_bbsplit_index = channel.empty()
    if ('bbsplit' in prepare_tool_indices) {
        if (bbsplit_index) {
            if (bbsplit_index.endsWith('.tar.gz')) {
                ch_bbsplit_index = UNTAR_BBSPLIT_INDEX ( [ [:], bbsplit_index ] ).untar.map { tup -> tup[1] }
            } else {
                ch_bbsplit_index = channel.value(file(bbsplit_index))
            }
        } else {
            channel
                .from(file(bbsplit_fasta_list))
                .splitCsv() // Read in 2 column csv file: short_name,path_to_fasta
                .flatMap { id, fa -> [ [ 'id', id ], [ 'fasta', file(fa, checkIfExists: true) ] ] } // Flatten entries to be able to groupTuple by a common key
                .groupTuple()
                .map { it -> it[1] } // Get rid of keys and keep grouped values
                .collect { entry -> [ entry ] } // Collect entries as a list to pass as "tuple val(short_names), path(path_to_fasta)" to module
                .set { ch_bbsplit_fasta_list }

            ch_bbsplit_index = BBMAP_BBSPLIT ( [ [:], [] ], [], ch_fasta, ch_bbsplit_fasta_list, true ).index
        }
    }

    //
    // Prepare rRNA fastas for rRNA removal (sortmerna, bowtie2, or ribodetector)
    //
    ch_sortmerna_index = channel.empty()
    ch_rrna_fastas = channel.empty()

    // Populate ch_rrna_fastas when sortmerna or bowtie2 is selected (ribodetector uses its own model)
    if (ribo_removal_tool in ['sortmerna', 'bowtie2', 'bowtie2_two_pass']) {
        ribo_db = file(sortmerna_fasta_list)
        ch_rrna_fastas = channel.from(ribo_db.readLines())
            .map { row -> file(row, checkIfExists: true) }
    }

    // Only build sortmerna index when sortmerna is selected as the rRNA removal tool
    if ('sortmerna' in prepare_tool_indices) {
        if (sortmerna_index) {
            if (sortmerna_index.endsWith('.tar.gz')) {
                ch_sortmerna_index = UNTAR_SORTMERNA_INDEX ( [ [:], sortmerna_index ] ).untar.map { tup -> tup[1] }
            } else {
                ch_sortmerna_index = channel.value(file(sortmerna_index))
            }
        } else {
            SORTMERNA_INDEX (
                channel.of([ [],[] ]),
                ch_rrna_fastas.collect().map { fastas -> [ 'rrna_refs', fastas ] },
                channel.of([ [],[] ])
            )
            ch_sortmerna_index = SORTMERNA_INDEX.out.index.first()
        }
    }

    //
    // Uncompress STAR index or generate from scratch if required
    //
    ch_star_index = channel.empty()
    if ('star' in prepare_tool_indices) {
        if (star_index) {
            if (star_index.endsWith('.tar.gz')) {
                ch_star_index = UNTAR_STAR_INDEX ( [ [:], star_index ] ).untar.map { tup -> tup[1] }
            } else {
                ch_star_index = channel.value(file(star_index))
            }
        } else {
            // Check if an AWS iGenome has been provided to use the appropriate version of STAR
            def is_aws_igenome = false
            if (fasta && gtf) {
                if ((file(fasta).getName() - '.gz' == 'genome.fa') && (file(gtf).getName() - '.gz' == 'genes.gtf')) {
                    is_aws_igenome = true
                }
            }
            if (is_aws_igenome) {
                ch_star_index = STAR_GENOMEGENERATE_IGENOMES ( ch_fasta, ch_gtf ).index
            } else {
                ch_star_index = STAR_GENOMEGENERATE ( ch_fasta.map { fasta_file -> [ [:], fasta_file ] }, ch_gtf.map { gtf_file -> [ [:], gtf_file ] } ).index.map { tup -> tup[1] }
            }
        }
    }

    // One Salmon index (fasta + transcript_fasta, --pseudo_aligner_kmer_size)
    // serves both TE pseudo-alignment (--pseudo_aligner salmon) and
    // strandedness auto-detection; --salmon_index short-circuits either.
    ch_salmon_index = channel.empty()
    if (salmon_index) {
        ch_salmon_index = salmon_index.endsWith('.tar.gz')
            ? UNTAR_SALMON_INDEX ( [ [:], salmon_index ] ).untar.map { tup -> tup[1] }
            : channel.value(file(salmon_index))
    } else if ((build_te_pseudo_index && pseudo_aligner == 'salmon') || build_salmon_index_for_strandedness) {
        ch_salmon_index = SALMON_INDEX ( ch_fasta, ch_transcript_fasta ).index
    }

    ch_kallisto_index_te = channel.empty()
    if (build_te_pseudo_index && pseudo_aligner == 'kallisto') {
        ch_kallisto_index_te = kallisto_index
            ? channel.value([ [:], file(kallisto_index) ])
            : KALLISTO_INDEX_TE ( ch_transcript_fasta.map { tx -> [ [:], tx ] } ).index
    }

    emit:
    fasta            = ch_fasta                  // channel: path(genome.fasta)
    gtf              = ch_gtf                    // channel: path(genome.gtf)
    canonical_gtf    = ch_canonical_gtf          // channel: path(canonical.gtf) - one-transcript-per-gene backbone
    fai              = ch_fai                    // channel: path(genome.fai)
    transcript_fasta = ch_transcript_fasta       // channel: path(transcript.fasta)
    chrom_sizes      = ch_chrom_sizes            // channel: path(genome.sizes)
    bbsplit_index    = ch_bbsplit_index          // channel: path(bbsplit/index/)
    rrna_fastas      = ch_rrna_fastas            // channel: path(sortmerna_fasta_list)
    sortmerna_index  = ch_sortmerna_index        // channel: path(sortmerna/index/)
    star_index       = ch_star_index             // channel: path(star/index/)
    salmon_index      = ch_salmon_index           // channel: path(salmon/index/)
    kallisto_index_te = ch_kallisto_index_te      // channel: [ meta, path(kallisto/index/) ] for TE pseudo-alignment
    versions          = ch_versions.ifEmpty(null) // channel: [ versions.yml ]
}
