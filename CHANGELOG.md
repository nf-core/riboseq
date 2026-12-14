# nf-core/riboseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.1.0 - xxxx-xx-xx

### `Added`

- [#249](https://github.com/nf-core/riboseq/pull/249) - Add `--ribo_removal_tool bowtie2_two_pass`, which also removes short rRNA fragments from single-end reads ([@FelixKrueger](https://github.com/FelixKrueger))
- [#257](https://github.com/nf-core/riboseq/pull/257) - Add `orf_class_genomic` and `gffcompare_class_code` to the ORF catalogue, placing each ORF against the reference annotation independently of the callers ([@FelixKrueger](https://github.com/FelixKrueger))
- [#266](https://github.com/nf-core/riboseq/pull/266) - Publish Trim Galore!'s JSON trimming report next to the text report in `preprocessing/trimgalore/` ([@FelixKrueger](https://github.com/FelixKrueger))

### `Changed`

- [#105](https://github.com/nf-core/riboseq/pull/105) - Run SortMeRNA with `--no-best` so each read stops at its first rRNA alignment instead of searching for the best one ([@JackCurragh](https://github.com/JackCurragh))
- [#130](https://github.com/nf-core/riboseq/issues/130) - **Breaking:** riboWaltz QC plots and tables are published to `riboseq_qc/ribowaltz/` instead of `psites/ribowaltz/ribowaltz_qc/` ([@FelixKrueger](https://github.com/FelixKrueger))
- [#240](https://github.com/nf-core/riboseq/pull/240) - Bump pipeline version to 2.1.0dev ([@pinin4fjords](https://github.com/pinin4fjords))
- [#247](https://github.com/nf-core/riboseq/pull/247) - Template update for nf-core/tools v4.2.2 ([@nf-core-bot](https://github.com/nf-core-bot), [@FelixKrueger](https://github.com/FelixKrueger))
- [#250](https://github.com/nf-core/riboseq/pull/250) - Update the ORF catalogue, Rp-Bp and gffcompare components to their latest nf-core/modules versions, bringing MMseqs2 20.ae60e and publishing Rp-Bp's ORF labels under `--save_reference` ([@FelixKrueger](https://github.com/FelixKrueger))
- [#252](https://github.com/nf-core/riboseq/pull/252) - Warn when `bowtie2_two_pass` is used with paired-end samples, which get the single pass ([@FelixKrueger](https://github.com/FelixKrueger))
- [#253](https://github.com/nf-core/riboseq/pull/253) - Update trimgalore module to 2.7.0 ([nf-core/modules#13942](https://github.com/nf-core/modules/pull/13942)) ([@FelixKrueger](https://github.com/FelixKrueger))
- [#254](https://github.com/nf-core/riboseq/pull/254) - Let Trim Galore! write the raw FastQC reports itself, keeping the separate FastQC process for `--skip_trimming` and UMI extraction ([@FelixKrueger](https://github.com/FelixKrueger))
- [#255](https://github.com/nf-core/riboseq/pull/255) - Count paired-end samples, not samplesheet rows, in the `bowtie2_two_pass` warning, and say why they get one pass ([@FelixKrueger](https://github.com/FelixKrueger))
- [#262](https://github.com/nf-core/riboseq/pull/262) - Update Ribotricer to 1.6.0 ([nf-core/modules#14415](https://github.com/nf-core/modules/pull/14415)), whose `--meta-min-reads` can be set through `--extra_ribotricer_detectorfs_args` ([@FelixKrueger](https://github.com/FelixKrueger))
- [#263](https://github.com/nf-core/riboseq/pull/263) - Infer strandedness from Salmon's `strand_mapping_bias` by updating `fastq_qc_trim_filter_setstrandedness` ([nf-core/modules#12979](https://github.com/nf-core/modules/pull/12979)) ([@FelixKrueger](https://github.com/FelixKrueger))
- [#272](https://github.com/nf-core/riboseq/pull/272) - Let the Trim Galore! subworkflow skip FastQC when Trim Galore! writes the raw reports ([nf-core/modules#14465](https://github.com/nf-core/modules/pull/14465)) ([@FelixKrueger](https://github.com/FelixKrueger))

### `Fixed`

- [#256](https://github.com/nf-core/riboseq/pull/256) - Classify Rp-Bp ORFs from Rp-Bp's own ORF labels instead of treating every Rp-Bp ORF as a canonical CDS ([@FelixKrueger](https://github.com/FelixKrueger))
- [#258](https://github.com/nf-core/riboseq/pull/258) - Stop nf-test runs warning that `--modules_testdata_base_path` is an invalid parameter ([@FelixKrueger](https://github.com/FelixKrueger))
- [#260](https://github.com/nf-core/riboseq/pull/260) - Publish FastQC reports for fastp-trimmed reads to `preprocessing/fastp/fastqc/`, as documented ([@FelixKrueger](https://github.com/FelixKrueger))
- [#263](https://github.com/nf-core/riboseq/pull/263) - Restore the Trim Galore! section in the MultiQC report, which MultiQC 1.35 reads only from Trim Galore!'s JSON report ([@FelixKrueger](https://github.com/FelixKrueger))
- [#269](https://github.com/nf-core/riboseq/pull/269) - Apply a `--rrna_blacklist` BED with strandless rows to both strands for stranded libraries, where those rows removed nothing and a BED5 failed ([@FelixKrueger](https://github.com/FelixKrueger))
- [#271](https://github.com/nf-core/riboseq/pull/271) - Remove a novel transcript whole when `--rrna_blacklist` overlaps one of its exons and keep it when only an intron overlaps, instead of leaving exons in the hybrid GTF without their transcript row ([nf-core/modules#14448](https://github.com/nf-core/modules/pull/14448)) ([@FelixKrueger](https://github.com/FelixKrueger))

### `Dependencies`

| Dependency    | Old version | New version |
| ------------- | ----------- | ----------- |
| `FastQC`      | 0.12.1      | 0.13.0      |
| `MMseqs2`     | 18.8cc5c    | 20.ae60e    |
| `Ribotricer`  | 1.3.3       | 1.6.0       |
| `Trim Galore` | 2.3.0       | 2.7.0       |

### `Deprecated`

## v2.0.0 - 2026-09-15

### `Credits`

Special thanks to the following for their contributions to this release:

- [@bediagan](https://github.com/bediagan)
- [Evangelos Karatzas](https://github.com/vagkaratzas)
- [Felix Krueger](https://github.com/FelixKrueger)
- [Friederike Hanssen](https://github.com/FriederikeHanssen)
- [Ira A Iosub](https://github.com/iraiosub)
- [Jack Tierney](https://github.com/JackCurragh)
- [Jonathan Manning](https://github.com/pinin4fjords)
- [Luisa Santus](https://github.com/luisas)
- [Matthias Hörtenhuber](https://github.com/mashehu)
- [Maxime U Garcia](https://github.com/maxulysse)
- [Sebastian Uhrig](https://github.com/suhrig)

### `Added`

- [#125](https://github.com/nf-core/riboseq/pull/125) - Add rRNA removal tool selection with support for SortMeRNA (default), Bowtie2, and RiboDetector ([@pinin4fjords](https://github.com/pinin4fjords))
- [#128](https://github.com/nf-core/riboseq/pull/128) - Add DESeq2-based deltaTE analysis as an alternative to anota2seq for translational efficiency analysis ([@pinin4fjords](https://github.com/pinin4fjords))
- [#131](https://github.com/nf-core/riboseq/pull/131) - Add ribotish quality output routing to MultiQC ([@pinin4fjords](https://github.com/pinin4fjords))
- [#135](https://github.com/nf-core/riboseq/pull/135) - Add optional read length equalisation to trim RNA-seq reads to match Ribo-seq lengths before quantification ([@pinin4fjords](https://github.com/pinin4fjords))
- [#136](https://github.com/nf-core/riboseq/pull/136) - Add RiboCode ORF detection with P-site analysis and metaplots ([@JackCurragh](https://github.com/JackCurragh))
- [#137](https://github.com/nf-core/riboseq/pull/137) - Add Salmon pseudo-alignment pathway for translational efficiency analysis ([@pinin4fjords](https://github.com/pinin4fjords))
- [#138](https://github.com/nf-core/riboseq/pull/138) - Add MultiQC configuration for BBSplit, Bowtie2 rRNA removal, UMItools, and UMIcollapse ([@pinin4fjords](https://github.com/pinin4fjords))
- [#140](https://github.com/nf-core/riboseq/pull/140) - Add P-site identification using plastid ([@suhrig](https://github.com/suhrig))
- [#141](https://github.com/nf-core/riboseq/pull/141) - Add in-frame P-site quantification method ([@suhrig](https://github.com/suhrig))
- [#142](https://github.com/nf-core/riboseq/pull/142) - Add `ribodetector_chunk_size` parameter to control RiboDetector memory usage ([@pinin4fjords](https://github.com/pinin4fjords))
- [#144](https://github.com/nf-core/riboseq/pull/144) - Add bigWig coverage tracks ([@suhrig](https://github.com/suhrig))
- [#154](https://github.com/nf-core/riboseq/pull/154) - Add riboWaltz QC plots to the MultiQC report via a new MultiQC riboWaltz module ([@pinin4fjords](https://github.com/pinin4fjords))
- [#161](https://github.com/nf-core/riboseq/issues/161) - Add a one-transcript-per-gene canonical annotation backbone via `--canonical_gtf` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#179](https://github.com/nf-core/riboseq/issues/179) - Wire an optional secondary reference annotation (`-a`) through to ribotish/predict ([@pinin4fjords](https://github.com/pinin4fjords))
- [#164](https://github.com/nf-core/riboseq/issues/164) - Add novel transcript discovery via StringTie or `--novel_gtf`, merged with the canonical backbone into a hybrid reference GTF ([@pinin4fjords](https://github.com/pinin4fjords))
- [#165](https://github.com/nf-core/riboseq/issues/165) - Add `--extended_orf_analysis` to route the hybrid GTF into the genome-BAM ORF callers ([@pinin4fjords](https://github.com/pinin4fjords))
- [#171](https://github.com/nf-core/riboseq/issues/171) - Add a second STAR pass against the hybrid transcriptome so RiboCode can call novel-transcript ORFs under `--extended_orf_analysis` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#170](https://github.com/nf-core/riboseq/issues/170) - Add PRICE as an opt-in ORF caller via `--run_price` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#169](https://github.com/nf-core/riboseq/issues/169) - Add Rp-Bp as an opt-in ORF caller via `--run_rpbp` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#167](https://github.com/nf-core/riboseq/issues/167) - Add a cross-caller cohort ORF catalogue under `--extended_orf_analysis`, with smORF peptide collapse (`--skip_orf_collapse`) and a consensus view (`--orf_min_callers`/`--orf_min_samples`) ([@pinin4fjords](https://github.com/pinin4fjords))
- [#166](https://github.com/nf-core/riboseq/issues/166) - Add per-ORF in-frame P-site quantification, emitting an ORF x sample count matrix ([@pinin4fjords](https://github.com/pinin4fjords))
- [#168](https://github.com/nf-core/riboseq/issues/168) - Add ORF-level differential translation analysis (anota2seq / deltaTE / DOTSeq) on top of the gene-level DTE ([@pinin4fjords](https://github.com/pinin4fjords))
- [#146](https://github.com/nf-core/riboseq/issues/146), [#149](https://github.com/nf-core/riboseq/issues/149) - Add per-sample UMI handling through an optional `with_umi` samplesheet column ([@pinin4fjords](https://github.com/pinin4fjords))
- [#226](https://github.com/nf-core/riboseq/pull/226) - Add `--smorf_max_aa` (default 100), setting the catalogue's `is_smorf` flag and the peptide-collapse scope without affecting `orf_class` ([@FelixKrueger](https://github.com/FelixKrueger))
- [#226](https://github.com/nf-core/riboseq/pull/226) - Add `uoORF`, `doORF` and `intORF` to the `orf_class` vocabulary ([@FelixKrueger](https://github.com/FelixKrueger))
- [#226](https://github.com/nf-core/riboseq/pull/226) - Add `is_smorf` and `orf_type_native` columns to the normalised and catalogue tables ([@FelixKrueger](https://github.com/FelixKrueger))

### `Fixed`

- [#133](https://github.com/nf-core/riboseq/pull/133) - Improve anota2seq documentation: fix typos in contrast file docs, document available `extra_anota2seq_run_args` options ([@pinin4fjords](https://github.com/pinin4fjords))
- [#145](https://github.com/nf-core/riboseq/pull/145) - Filter to primary alignments before UMI-tools dedup ([@pinin4fjords](https://github.com/pinin4fjords))
- [#147](https://github.com/nf-core/riboseq/pull/147) - Fix RiboCode error handling and P-site detection failures ([@pinin4fjords](https://github.com/pinin4fjords))
- [#148](https://github.com/nf-core/riboseq/pull/148) - Update all nf-core modules/subworkflows to latest versions, migrate to topic-based version reporting, fix publishing paths for new subworkflow nesting ([@pinin4fjords](https://github.com/pinin4fjords))
- [#151](https://github.com/nf-core/riboseq/pull/151) - Always skip validation of `igenomes_base` to prevent S3 access errors ([@pinin4fjords](https://github.com/pinin4fjords))
- [#155](https://github.com/nf-core/riboseq/pull/155) - Drop `if (params.skip_X)` wrappers in `conf/modules.config` so the Nextflow 26.04 v2 strict config parser accepts the file ([@pinin4fjords](https://github.com/pinin4fjords))
- [#193](https://github.com/nf-core/riboseq/pull/193) - Re-pin `custom/orfnormalise` (nf-core/modules#12173) to fix ribotish `GenomePos` coordinate parsing (0-based, was treated as 1-based), which shifted ribotish-derived catalogue ORFs out of frame ([@pinin4fjords](https://github.com/pinin4fjords))
- [#194](https://github.com/nf-core/riboseq/pull/194) - Update `dotseq/dotseq` (nf-core/modules#12230) so the DOTSeq heatmap actually renders, and pass `--orf_type_main_value canonical_cds` to pair the heatmap against riboseq's main-ORF label ([@pinin4fjords](https://github.com/pinin4fjords))
- [#213](https://github.com/nf-core/riboseq/pull/213) - Anchor the subworkflow-level `withName` selectors so `GTF_HYBRIDMERGE_GFFCOMPARE` and `ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE` config applies in-pipeline; the hybrid GTF had been silently dropping every novel transcript ([@pinin4fjords](https://github.com/pinin4fjords))
- [#195](https://github.com/nf-core/riboseq/issues/195) - Honour the `salmon`, `sortmerna` and `bbsplit` attributes of a `--genome` stanza, which were ignored where the equivalent `--salmon_index`, `--sortmerna_index` and `--bbsplit_index` parameters worked ([@pinin4fjords](https://github.com/pinin4fjords))
- [#199](https://github.com/nf-core/riboseq/issues/199) - Pin `ribotish/predict` conda environment to Python 3.13.9 to match the container and avoid Python 3.14's `forkserver` default breaking ribotish's fork-only multiprocessing ([@pinin4fjords](https://github.com/pinin4fjords))
- [#204](https://github.com/nf-core/riboseq/pull/204) - Include ORFs on novel transcripts in ORF-level DTE, by quantifying the RNA-seq denominator against the full reference transcriptome augmented with the novel intergenic transcripts so novel genes gain a host-gene row ([@pinin4fjords](https://github.com/pinin4fjords))
- [#210](https://github.com/nf-core/riboseq/pull/210)
  - Correct the Trim Galore! description in the usage and output docs: the 2.x series is a self-contained Rust program with FastQC reporting built in, not a wrapper around external Cutadapt and FastQC installations ([@FelixKrueger](https://github.com/FelixKrueger))
  - Correct the `--cores` note in the usage and output docs, which dated from the 0.6.x Perl era: worker cores are capped at 8 (not 4), multi-core trimming needs more than 4 CPUs for single-end and more than 5 for paired-end data, and the 2.x N+4 thread model is described. Also fixes a 404 changelog link (`Changelog.md` → `CHANGELOG.md`) ([@FelixKrueger](https://github.com/FelixKrueger))
- [#225](https://github.com/nf-core/riboseq/pull/225) - Give the `BAM_DEDUP_UMI_HYBRID` and `BAM_DEDUP_UMI_HYBRID_RNA` aliases their own `SAMTOOLS_SORT` and `UMITOOLS_PREPAREFORRSEM` directives. Both were configured only for the plain `BAM_DEDUP_UMI` alias, so with `--with_umi` plus a novel-transcript source and `--contrasts` the run aborted with `Input and output names are the same, use "task.ext.prefix" to disambiguate!`, and the name-sort `-n` was silently dropped ([@FelixKrueger](https://github.com/FelixKrueger))
- [#220](https://github.com/nf-core/riboseq/pull/220) - Strip the meta map from `BAM_DEDUP_UMI.out.multiqc_files` before mixing it into the MultiQC channel. The subworkflow emits `[ meta, file ]` tuples despite documenting the output as `channel: file`, and `MULTIQC` flattens that channel, so with `--with_umi` the run failed with `Not a valid path value type: java.util.LinkedHashMap` ([@FelixKrueger](https://github.com/FelixKrueger))
- [#197](https://github.com/nf-core/riboseq/issues/197) - Consolidate Salmon indexing in `PREPARE_GENOME`: strandedness auto-detection and TE pseudo-alignment (`--pseudo_aligner salmon`) now share one eagerly-built index instead of duplicating it via `SALMON_INDEX_TE`, and `--salmon_index` is honoured for both, publishing under `genome/index/` only. Also adds the missing `kallisto` row to the `--genome` stanza table and a `minimum: 1` bound on `--pseudo_aligner_kmer_size` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#200](https://github.com/nf-core/riboseq/issues/200) - Audit value versus queue channel usage across the workflow and subworkflows, drop the `.first()` calls that only emitted `useless when applied to a value channel` warnings, document the value-channel contract on the reference inputs that feed per-sample fan-outs, and snapshot the `hybrid_star` outputs so a partial Ribo-seq sample set fails the extended-ORF tests ([@pinin4fjords](https://github.com/pinin4fjords))
- [#207](https://github.com/nf-core/riboseq/pull/207) - Resolve PRICE ORF `gene_id` from the transcript ID in the `Id` column instead of PRICE's own `Gene` column, which concatenates multiple overlapping gene IDs with underscores and dropped PRICE-only ORFs from the RNA-seq join in `dte/orf_level/orf_combined_counts.tsv` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#207](https://github.com/nf-core/riboseq/pull/207) - Resolve ORF catalogue gene ids against the union of the full multi-isoform annotation and the novel transcripts instead of the canonical backbone, so ORFs called on non-representative isoforms (PRICE and Rp-Bp are handed the full annotation by design) keep a gene id that joins against the ORF-level DTE RNA denominator ([@pinin4fjords](https://github.com/pinin4fjords))
- [#209](https://github.com/nf-core/riboseq/pull/209) - Give Rp-Bp and PRICE the full reference with the novel intergenic genes appended under `--extended_orf_analysis`, so both bring novel transcripts into scope without collapsing to the one-transcript-per-gene backbone the hybrid GTF is built on ([@pinin4fjords](https://github.com/pinin4fjords))
- [#217](https://github.com/nf-core/riboseq/pull/217) - Re-pin `gedi/indexgenome` and `gedi/price` (nf-core/modules#12451) so the GEDI index carries its FASTA and the `.oml`'s absolute paths are repointed at read time, fixing `--run_price` failing in PRICE's `PriceCodonInference` where the path GEDI recorded for the staged input was never materialised ([@FelixKrueger](https://github.com/FelixKrueger), [@pinin4fjords](https://github.com/pinin4fjords))
- [#228](https://github.com/nf-core/riboseq/pull/228) - Let the `nf-test` workflow report `confirm-pass` on docs-only PRs, which previously left them permanently blocked ([@FelixKrueger](https://github.com/FelixKrueger))
- [#229](https://github.com/nf-core/riboseq/pull/229) - Raise `CUSTOM_ORFMERGE`'s wall-clock limit so a genome-scale cohort merge completes on its first attempt ([@FelixKrueger](https://github.com/FelixKrueger))
- [#230](https://github.com/nf-core/riboseq/pull/230) - Pin `DESEQ2_DELTATE_ORF`'s cpus and raise its wall-clock limit so genome-scale ORF-level deltaTE contrasts complete on their first attempt ([@FelixKrueger](https://github.com/FelixKrueger))
- [#235](https://github.com/nf-core/riboseq/pull/235) - Post-release-review cleanup: `--skip_gtf_transcript_filter` Elvis-operator bug, `DESEQ2_DELTATE` batch-column flag name, deltaTE contrast subsetting, `orf_count_matrix` zero-fill for zero-P-site samples, `RIBOCODE_METAPLOTS` abort-vs-skip, and two vendored-subworkflow fixes (nf-core/modules#12895, #12896); reverted the temporary CI runner swap ([@pinin4fjords](https://github.com/pinin4fjords))
- [#236](https://github.com/nf-core/riboseq/pull/236) - Fix `QUANTIFY_INFRAME_PSITE_PLASTID`'s singularity container URL, which used `==` instead of `:` as the tag separator and 404'd against depot.galaxyproject.org ([@pinin4fjords](https://github.com/pinin4fjords))
- [#237](https://github.com/nf-core/riboseq/pull/237) - Address #234 release-PR review feedback: complete the `CHANGELOG`/`CITATIONS` tables, fix stale `README`/`docs/output.md` content and paths, add the missing `quantify_inframe_psite_plastid` meta.yml, pin `r-base` in the local `deseq2/deltate` environment, warn on `--te_quantification_method plastid_psite` with `--skip_plastid`, and drop implicit `it` from `conf/modules.config` `saveAs` closures ([@pinin4fjords](https://github.com/pinin4fjords))
- [#238](https://github.com/nf-core/riboseq/pull/238) - Drop dead `versions.yml` `saveAs` guards in `conf/modules.config` for modules that now report their version purely via a topic-channel `eval()` tuple and never write the file, and move the workflow's topic-versions collection next to where it's consumed, ahead of MultiQC ([@pinin4fjords](https://github.com/pinin4fjords))
- [#239](https://github.com/nf-core/riboseq/pull/239) - Adopt Nextflow strict-syntax conventions (`channel.` instead of `Channel.`, named closure parameters instead of implicit `it`, drop unused variables/`take:` parameters) across the pipeline's own code, and drop the redundant `/main` suffix from three local-subworkflow `include` paths flagged in #234 review ([@pinin4fjords](https://github.com/pinin4fjords))

### `Removed`

- [#197](https://github.com/nf-core/riboseq/issues/197) - **Breaking:** remove `--min_mapped_reads`, `--skip_pseudo_alignment` and `--skip_alignment`, none of which worked. `--min_mapped_reads` was an unused remnant of nf-core/rnaseq, `--skip_pseudo_alignment` only influenced whether a Salmon index was built and crashed strandedness inference when set, and an index-only run via `--skip_alignment` is not a supported mode for this pipeline ([@pinin4fjords](https://github.com/pinin4fjords))
- [#197](https://github.com/nf-core/riboseq/issues/197) - Remove the `fail_mapped_samples` MultiQC section, which was only ever populated by the `--min_mapped_reads` filter ([@pinin4fjords](https://github.com/pinin4fjords))
- [#222](https://github.com/nf-core/riboseq/pull/222) - Build the cross-caller ORF catalogue, per-ORF P-site quantification and ORF-level DTE from `--extended_orf_analysis` alone, instead of also requiring a novel-transcript source. `--skip_stringtie` defaults to `true`, so `--extended_orf_analysis true` on its own previously produced no catalogue, no `orf_quantification/` and no ORF-level DTE. Hybrid annotation is still routed into the ORF callers only when StringTie runs or `--novel_gtf` is supplied. Without a novel source the ORF-level RNA denominator now reuses the primary Salmon matrix rather than rebuilding a second STAR index and requantifying. **Note for anyone already passing `--extended_orf_analysis true` without a novel-transcript source: that combination previously did nothing beyond a warning, and now produces the full ORF catalogue, per-ORF P-site quantification and ORF-level DTE — so expect new output directories and additional compute, MMseqs2 clustering included.** ([@FelixKrueger](https://github.com/FelixKrueger))

### `Changed`

- [#129](https://github.com/nf-core/riboseq/pull/129) - Bump pipeline version to 1.3.0dev ([@iraiosub](https://github.com/iraiosub))
- [#152](https://github.com/nf-core/riboseq/pull/152) - Update ribodetector module to 0.3.3 (nf-core/modules#11131) ([@pinin4fjords](https://github.com/pinin4fjords))
- [#154](https://github.com/nf-core/riboseq/pull/154) - Add riboWaltz QC plots to the MultiQC report via a new MultiQC riboWaltz module ([@pinin4fjords](https://github.com/pinin4fjords))
- [#160](https://github.com/nf-core/riboseq/issues/160) - Change the default `--te_quantification_method` from `alignment` (STAR + Salmon) to `plastid_psite` (in-frame P-site counts). **Breaking:** per-gene counts are not comparable to Salmon-based runs; pass `--te_quantification_method alignment` to restore the previous behaviour. ([@pinin4fjords](https://github.com/pinin4fjords))
- [#162](https://github.com/nf-core/riboseq/issues/162) - Document that Ribo-TISH `quality` continues to consume the canonical annotation (P-site offset calibration uses CDS-bearing canonical transcripts; mixing CDS-absent novel transcripts would degrade calibration without adding diagnostic signal) ([@pinin4fjords](https://github.com/pinin4fjords))
- [#163](https://github.com/nf-core/riboseq/issues/163) - Demote Ribotricer from the default ORF caller set to opt-in: replace `--skip_ribotricer` (default `false`) with `--run_ribotricer` (default `false`), warn at runtime when enabled, and exclude its score column from cross-caller rank aggregation. The default caller set is now Ribo-TISH + RiboCode; agreement logic is parameterised on the runtime-enabled caller set ([@pinin4fjords](https://github.com/pinin4fjords))
- [#194](https://github.com/nf-core/riboseq/pull/194) - Update all nf-core modules and subworkflows to their latest revisions and reconcile the pipeline with the changed component interfaces ([@pinin4fjords](https://github.com/pinin4fjords))
- [#194](https://github.com/nf-core/riboseq/pull/194) - Raise the minimum Nextflow version to `25.10.0`, required by nf-schema 2.7.2 ([@pinin4fjords](https://github.com/pinin4fjords))
- [#196](https://github.com/nf-core/riboseq/issues/196) - **Breaking:** reorganise outputs into category-based directories for alignment, reference indexes, ORF prediction, quantification, transcript assembly and translational efficiency ([@pinin4fjords](https://github.com/pinin4fjords))
- [#156](https://github.com/nf-core/riboseq/pull/156) - Template update for nf-core/tools v4.0.2 ([@nf-core-bot](https://github.com/nf-core-bot), [@pinin4fjords](https://github.com/pinin4fjords))
- [#210](https://github.com/nf-core/riboseq/pull/210)
  - Update trimgalore module to 2.3.0 (nf-core/modules#12331) ([@FelixKrueger](https://github.com/FelixKrueger))
  - **Behaviour change carried by Trim Galore 2.3.0:** poly-G trimming of R2 is corrected to trim the 3' poly-G tail rather than a 5' poly-C head ([TrimGalore#322](https://github.com/FelixKrueger/TrimGalore/pull/322)). Poly-G trimming is on by default, so paired-end libraries lose marginally more R2 bases and slightly fewer pairs drop below the length cutoff; per-sample read counts and every downstream checksum shift accordingly, and the pipeline test snapshots have been regenerated. Single-end libraries (including Ribo-seq) are unaffected, and adapter and quality trimming are unchanged. ([@FelixKrueger](https://github.com/FelixKrueger))
- [#197](https://github.com/nf-core/riboseq/issues/197) - Honour `--fastp_merge` and `--save_merged_fastq`, which were overridden by hardcoded `false` values in the preprocessing subworkflow call ([@pinin4fjords](https://github.com/pinin4fjords))
- [#197](https://github.com/nf-core/riboseq/issues/197) - Make `--pseudo_aligner` select the tool used by `--te_quantification_method pseudo`, which always ran Salmon regardless of the setting. kallisto is now a working alternative, with `--kallisto_index`, `--kallisto_quant_fraglen`, `--kallisto_quant_fraglen_sd` and `--extra_kallisto_quant_args`. TE pseudo-alignment outputs move to `quantification/<pseudo_aligner>_te_pseudo`, unchanged for the default `salmon` ([@pinin4fjords](https://github.com/pinin4fjords))
- [#205](https://github.com/nf-core/riboseq/pull/205) - Template update for nf-core/tools v4.0.3 ([@nf-core-bot](https://github.com/nf-core-bot), [@pinin4fjords](https://github.com/pinin4fjords))
- [#226](https://github.com/nf-core/riboseq/pull/226) - **Breaking:** `orf_class` is now purely positional and `smORF` is gone; select short ORFs with the new `is_smorf` column ([@FelixKrueger](https://github.com/FelixKrueger))
- [#226](https://github.com/nf-core/riboseq/pull/226) - **Breaking:** some `orf_class` values change, notably `Overlap_uORF`/`Overlap_dORF` to `uoORF`/`doORF` and `internal`/`iORF` to `intORF`; see `docs/output.md` for the full vocabulary ([@FelixKrueger](https://github.com/FelixKrueger))
- [#226](https://github.com/nf-core/riboseq/pull/226) - Catalogue row counts change in both directions as a result of the merge and collapse changes ([@FelixKrueger](https://github.com/FelixKrueger))
- [#226](https://github.com/nf-core/riboseq/pull/226) - Cross-caller clustering now measures reciprocal overlap on exon blocks rather than the outer genomic span, and uses complete linkage ([@FelixKrueger](https://github.com/FelixKrueger))
- [#231](https://github.com/nf-core/riboseq/pull/231) - Bump pipeline version to 2.0.0 ([@pinin4fjords](https://github.com/pinin4fjords))
- [#233](https://github.com/nf-core/riboseq/pull/233) - Replace the hand-crafted workflow diagram with an [nf-metro](https://github.com/pinin4fjords/nf-metro)-rendered metro map, generated from a new `assets/metro_map.mmd` source with `%%metro process:` mappings for `nf-metro serve` live-progress overlays ([@pinin4fjords](https://github.com/pinin4fjords))
- [#232](https://github.com/nf-core/riboseq/pull/232) - Template update for nf-core/tools v4.1.0 ([@nf-core-bot](https://github.com/nf-core-bot), [@pinin4fjords](https://github.com/pinin4fjords))

### `Parameters`

| Old parameter             | New parameter                            |
| ------------------------- | ---------------------------------------- |
| `--skip_ribotricer`       | `--run_ribotricer`                       |
| `--min_mapped_reads`      |                                          |
| `--skip_pseudo_alignment` |                                          |
| `--skip_alignment`        |                                          |
| `--hook_url`              |                                          |
|                           | `--te_quantification_method`             |
|                           | `--pseudo_aligner`                       |
|                           | `--kallisto_index`                       |
|                           | `--kallisto_quant_fraglen`               |
|                           | `--kallisto_quant_fraglen_sd`            |
|                           | `--extra_kallisto_quant_args`            |
|                           | `--ribo_removal_tool`                    |
|                           | `--skip_ribocode`                        |
|                           | `--extra_ribocode_gtfupdate_args`        |
|                           | `--extra_ribocode_prepare_args`          |
|                           | `--extra_ribocode_metaplots_args`        |
|                           | `--extra_ribocode_ribocode_args`         |
|                           | `--translational_efficiency_method`      |
|                           | `--extra_deltate_args`                   |
|                           | `--te_lfc_threshold`                     |
|                           | `--rna_lfc_threshold`                    |
|                           | `--ribo_lfc_threshold`                   |
|                           | `--equalise_read_lengths`                |
|                           | `--equalise_read_lengths_target`         |
|                           | `--skip_plastid`                         |
|                           | `--plastid_min_length`                   |
|                           | `--plastid_max_length`                   |
|                           | `--plastid_default_psite_offset`         |
|                           | `--extra_plastid_metagene_generate_args` |
|                           | `--extra_plastid_psite_args`             |
|                           | `--extra_plastid_make_wiggle_args`       |
|                           | `--skip_coverage_tracks`                 |
|                           | `--ribodetector_chunk_size`              |
|                           | `--canonical_gtf`                        |
|                           | `--skip_stringtie`                       |
|                           | `--novel_gtf`                            |
|                           | `--gffcompare_class_codes`               |
|                           | `--rrna_blacklist`                       |
|                           | `--extra_stringtie_args`                 |
|                           | `--extra_stringtie_merge_args`           |
|                           | `--extended_orf_analysis`                |
|                           | `--run_price`                            |
|                           | `--extra_price_indexgenome_args`         |
|                           | `--extra_price_price_args`               |
|                           | `--run_rpbp`                             |
|                           | `--extra_rpbp_preparegenome_args`        |
|                           | `--extra_rpbp_predictorfs_args`          |
|                           | `--extra_orf_deltate_args`               |
|                           | `--extra_orf_anota2seq_run_args`         |
|                           | `--extra_dotseq_args`                    |
|                           | `--smorf_max_aa`                         |
|                           | `--skip_orf_collapse`                    |
|                           | `--orf_min_callers`                      |
|                           | `--orf_min_samples`                      |
|                           | `--umitools_dedup_primary_only`          |

### `Dependencies`

| Dependency         | Old version | New version |
| ------------------ | ----------- | ----------- |
| `Nextflow`         | 25.04.8     | 25.10.4     |
| `MultiQC`          | 1.32        | 1.35        |
| `nf-schema`        | 2.5.1       | 2.7.2       |
| `plastid`          |             | 0.6.1       |
| `bedtools`         |             | 2.31.1      |
| `bedGraphToBigWig` |             | 482         |
| `AGAT`             |             | 1.6.1       |
| `Trim Galore`      | 0.6.10      | 2.3.0       |
| `bbmap`            | 39.10       | 39.18       |
| `cutadapt`         | 4.6         | 5.2         |
| `fastp`            | 1.0.1       | 1.1.0       |
| `ribotish`         | 0.2.7       | 0.2.8       |
| `samtools`         | 1.21        | 1.23.1      |
| `htslib`           | 1.21        | 1.23.1      |
| `umi_tools`        | 1.1.5       | 1.1.6       |
| `Bowtie2`          |             | 2.5.4       |
| `RiboDetector`     |             | 0.3.3       |
| `RiboCode`         |             | 1.2.15      |
| `Rp-Bp`            |             | 4.0.1       |
| `GEDI` (PRICE)     |             | 1.0.6a      |
| `StringTie`        |             | 2.2.3       |
| `gffcompare`       |             | 0.12.6      |
| `MMseqs2`          |             | 18.8cc5c    |
| `DOTSeq`           |             | 1.0.0       |
| `DESeq2`           |             | 1.42.0      |
| `seqkit`           |             | 2.13.0      |
| `kallisto`         |             | 0.51.1      |

## v1.2.0 - 2025-12-03

### `Added`

- [#113](https://github.com/nf-core/riboseq/pull/113) - Add P-site identification with riboWaltz ([@iraiosub](https://github.com/iraiosub), reviewed by [@JackCurragh](https://github.com/JackCurragh))

### `Parameters`

| Old parameter | New parameter            |
| ------------- | ------------------------ |
|               | `--skip_ribowaltz`       |
|               | `--extra_ribowaltz_args` |
|               | `--fastp_merge`          |

### `Changed`

- [#103](https://github.com/nf-core/riboseq/pull/103) - Updated the JSON schema to make input validation stricter([@andreirie](https://github.com/andreirie))
- [#118](https://github.com/nf-core/riboseq/pull/118) - Template update for nf-core/tools v3.5.1 ([@nf-corebot](https://github.com/nf-corebot))
- [#111](https://github.com/nf-core/riboseq/pull/111) - Template update for nf-core/tools v3.4.1 ([@nf-corebot](https://github.com/nf-corebot), [@maxulysse](https://github.com/maxulysse), reviewed by [@mashehu](https://github.com/mashehu))
- [#115](https://github.com/nf-core/riboseq/pull/115) - Prerelease changes v1.2.0 ([@iraiosub](https://github.com/iraiosub), reviewed by [@JackCurragh](https://github.com/JackCurragh))
- [#117](https://github.com/nf-core/riboseq/pull/117) - Update modules: `fq/lint`, `fq/subsample` and `sortmerna`([@iraiosub](https://github.com/iraiosub), reviewed by [@mashehu](https://github.com/mashehu))
- [#120](https://github.com/nf-core/riboseq/pull/120) - Bump Nextflow minimum version to 25.04.8 ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@iraiosub](https://github.com/iraiosub))
- [#121](https://github.com/nf-core/riboseq/pull/121) - Remove conda from CI due to upstream ribotish Python 3.14 incompatibility ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@iraiosub](https://github.com/iraiosub))

### `Fixed`

- [#114](https://github.com/nf-core/riboseq/pull/114) - Fix order of steps in metro map ([#109](https://github.com/nf-core/riboseq/issues/109)): UMI-tools extract is now correctly placed before adaptor trimming ([@iraiosub](https://github.com/iraiosub), reviewed by [@JackCurragh](https://github.com/JackCurragh))
- [#117](https://github.com/nf-core/riboseq/pull/117) - Update `ribowaltz` module containing a conda dependencies fix and add missing versions to MultiQC ([@iraiosub](https://github.com/iraiosub), reviewed by [@mashehu](https://github.com/mashehu))
- [#124](https://github.com/nf-core/riboseq/pull/124) - Placed `ribowaltz` versions inside conditional ([@iraiosub](https://github.com/iraiosub), reviewed by [@pinin4fjords](https://github.com/pinin4fjords))
- [#126](https://github.com/nf-core/riboseq/pull/126) - Update `fastq_qc_trim_filter_setstrandedness` subworkflow to ensure compatibility with the `fastq_fastqc_umitools_fastp` subworkflow ([@iraiosub](https://github.com/iraiosub))

### `Dependencies`

| Dependency  | Old version | New version |
| ----------- | ----------- | ----------- |
| `fastp`     | 0.23.4      | 1.0.1       |
| `MultiQC`   | 1.27        | 1.32        |
| `umitools`  | 1.1.5       | 1.1.6       |
| `SortMeRNA` | 4.3.6       | 4.3.7       |
| `Nextflow`  | 24.04.2     | 25.04.8     |

### `Deprecated`

## v1.1.0 - 2025-01-30

### `Added`

### `Changed`

- [#61](https://github.com/nf-core/riboseq/pull/61) - Update Metro Map ([@maxulysse](https://github.com/maxulysse), reviewed by [@drpatelh](https://github.com/drpatelh))
- [#71](https://github.com/nf-core/riboseq/pull/71) - Template update for nf-core/tools v3.0.2 ([@nf-corebot](https://github.com/nf-corebot), ([@maxulysse](https://github.com/maxulysse), reviewed by [@JackCurragh](https://github.com/JackCurragh)), [@FelixKrueger](https://github.com/FelixKrueger))
- [#73](https://github.com/nf-core/riboseq/pull/73) - Pipeline level snapshots with nf-test (([@maxulysse](https://github.com/maxulysse), reviewed by [@pinin4fjords](https://github.com/pinin4fjords)))
- [#77](https://github.com/nf-core/riboseq/pull/77) - Update `RIBOTRICER_PREPAREORFS` to increase resource allocation ([@iraiosub](https://github.com/iraiosub))
- [#83](https://github.com/nf-core/riboseq/pull/83) - Fix skip_ribotish ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#85](https://github.com/nf-core/riboseq/pull/85) - Rationalise sorted bam/bai publishing ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#86](https://github.com/nf-core/riboseq/pull/86) - Important! Template update for nf-core/tools v3.2.0 ([@nf-core-bot](https://github.com/nf-core-bot), review by [@pinin4fjords](https://github.com/pinin4fjords))
- [#87](https://github.com/nf-core/riboseq/pull/87) - Bump versions pre-release to 1.1.0 ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#92](https://github.com/nf-core/riboseq/pull/92) - Bump anota2seq for ordering fix ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#93](https://github.com/nf-core/riboseq/pull/93) - Bump anota2seq for dollar fix ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#94](https://github.com/nf-core/riboseq/pull/94) - Fix value channel for multi-contrast case ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#96](https://github.com/nf-core/riboseq/pull/96) - Fix minor linting issue for release ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#97](https://github.com/nf-core/riboseq/pull/97) - Remove the on_pull_request_target trigger from the download test ([@pinin4fjords](https://github.com/pinin4fjords))
- [#98](https://github.com/nf-core/riboseq/pull/98) - Bump gunzip due to release CI failure ([@pinin4fjords](https://github.com/pinin4fjords))
- [#99](https://github.com/nf-core/riboseq/pull/99) - Remove conda from release CI ([@pinin4fjords](https://github.com/pinin4fjords))
- [#100](https://github.com/nf-core/riboseq/pull/100) - Fix gunzip in snapshot ([@pinin4fjords](https://github.com/pinin4fjords))

### `Fixed`

- [#60](https://github.com/nf-core/riboseq/pull/60) - Pass empty value to samtools sort in UMI handling branch ([@JackCurragh](https://github.com/JackCurragh), reviewed by [@FelixKrueger](https://github.com/FelixKrueger), [@maxulysse](https://github.com/maxulysse))
- [#61](https://github.com/nf-core/riboseq/pull/61) - Update subworkflow `utils_nfcore_pipeline` ([@maxulysse](https://github.com/maxulysse), reviewed by [@drpatelh](https://github.com/drpatelh))
- [#75](https://github.com/nf-core/riboseq/pull/75) - UMI fixes: solve deduplication issue and update input handling for Salmon ([@iraiosub](https://github.com/iraiosub), reviewed by [@FelixKrueger](https://github.com/FelixKrueger), [@pinin4fjords](https://github.com/pinin4fjords))
- [#79](https://github.com/nf-core/riboseq/pull/75) - Move UMI handling to subworkflow, update modules and subworkflows, deal with docs and config fallout ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))
- [#90](https://github.com/nf-core/riboseq/pull/90) - --subset_to_contrast_samples must be true for anota2seq ([@pinin4fjords](https://github.com/pinin4fjords), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| `MultiQC`  | 1.21        | 1.25.1      |

### `Parameters`

| Old parameter                        | New parameter         |
| ------------------------------------ | --------------------- |
|                                      | `--help_full`         |
|                                      | `--show_hidden`       |
|                                      | `--skip_linting`      |
|                                      | `--extra_fqlint_args` |
|                                      | `--umi_dedup_tool`    |
| `--validationFailUnrecognisedParams` |                       |
| `--validationLenientMode`            |                       |
| `--validationSchemaIgnoreParams`     |                       |
| `--validationShowHiddenParams`       |                       |

### `Deprecated`

## v1.0.1 - 2024-04-17

### `Added`

- [#53](https://github.com/nf-core/riboseq/pull/53) - Bump to v1.0.1 and set Zenodo ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#54](https://github.com/nf-core/riboseq/pull/54) - Add legal logos and first metro map ([@FelixKrueger](https://github.com/FelixKrueger), review by [@maxulysse](https://github.com/maxulysse))

### `Fixed`

- [#57](https://github.com/nf-core/riboseq/pull/57) - Minor spacing changes to logo svg ([@JackCurragh](https://github.com/JackCurragh), reviewed by [@FelixKrueger](https://github.com/FelixKrueger))

## v1.0.0 - 2024-04-12

Initial release of nf-core/riboseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#3](https://github.com/nf-core/riboseq/pull/3) - Re-initialise base template ([@maxulysse](https://github.com/maxulysse), review by [@pinin4fjords](https://github.com/pinin4fjords))
- [#4](https://github.com/nf-core/riboseq/pull/4) - Initialise testing an base template functionality ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#8](https://github.com/nf-core/riboseq/pull/8) - Preprocessing from rnaseq ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse) review by [@adamrtalbot](https://github.com/adamrtalbot))
- [#10](https://github.com/nf-core/riboseq/pull/10) - Take preprocessing from nf-core ([@pinin4fjords](https://github.com/pinin4fjords), review by [@adamrtalbot](https://github.com/adamrtalbot))
- [#12](https://github.com/nf-core/riboseq/pull/12) - Add alignment via STAR + postprocessing (([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#35](https://github.com/nf-core/riboseq/pull/35) - Sortmerna: index once ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#40](https://github.com/nf-core/riboseq/pull/40) - Ribotricer orf prediction ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#42](https://github.com/nf-core/riboseq/pull/42) - Add alignment based quantification with Salmon ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#43](https://github.com/nf-core/riboseq/pull/43) - Add translational efficiency analysis with anota2seq ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))

### `Changed`

- [#9](https://github.com/nf-core/riboseq/pull/9) - Important! Template update for nf-core/tools v2.12 ([nf-core-bot](https://github.com/nf-core-bot), review by [@pinin4fjords](https://github.com/pinin4fjords))
- [#32](https://github.com/nf-core/riboseq/pull/32) - Nf core template merge 2.13 (manual) ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse), [@adamrtalbot](https://github.com/adamrtalbot))
- [#38](https://github.com/nf-core/riboseq/pull/38) - Important! Template update for nf-core/tools v2.13.1 ([@nf-core-bot](https://github.com/nf-core-bot), [@pinin4fjords](https://github.com/pinin4fjords))
- [#46](https://github.com/nf-core/riboseq/pull/46) - Prerelease changes v1.0.0 ([@pinin4fjords](https://github.com/pinin4fjords), review by [@FelixKrueger](https://github.com/FelixKrueger))
- [#51](https://github.com/nf-core/riboseq/pull/51) - Change to custom logo ([@JackCurragh](https://github.com/jackcurragh), review by [@FelixKrueger](https://github.com/FelixKrueger))

### `Fixed`

- [#5](https://github.com/nf-core/riboseq/pull/5) - Fix linting ([@maxulysse](https://github.com/maxulysse), review by [@pinin4fjords](https://github.com/pinin4fjords))
- [#34](https://github.com/nf-core/riboseq/pull/34) - Fix order of preprocessing steps ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#36](https://github.com/nf-core/riboseq/pull/36) - Bump bbsplit module to prevent index overwrites ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#44](https://github.com/nf-core/riboseq/pull/44) - Fix lack of fastqc in multiqc report ([@pinin4fjords](https://github.com/pinin4fjords), review by [@mashehu](https://github.com/mashehu))
- [#45](https://github.com/nf-core/riboseq/pull/45) - Update CI from rnaseq, strip unused rnaseq components ([@pinin4fjords](https://github.com/pinin4fjords), review by [@jfy133](https://github.com/jfy133))
- [#48](https://github.com/nf-core/riboseq/pull/48) - Remove stub option from download in CI ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))
- [#49](https://github.com/nf-core/riboseq/pull/49) - Fix CI ([@pinin4fjords](https://github.com/pinin4fjords), review by [@adamrtalbot](https://github.com/adamrtalbot))
- [#50](https://github.com/nf-core/riboseq/pull/50) - V1.0.0 release review fixes ([@pinin4fjords](https://github.com/pinin4fjords), review by [@maxulysse](https://github.com/maxulysse))

### `Dependencies`

### `Deprecated`
