#!/usr/bin/env nextflow

/*
========================================================================================
    COASSEMBLY vOTU PIPELINE
========================================================================================
    Author: Alfie Sloman
    QC (fastp) -> co-assembly -> geNomad -> stringent filter -> extract
    -> dereplicate (vOTUs) -> subsample -> map -> CoverM abundance table

    Integrated QC: takes RAW reads, trims once with fastp, and uses the trimmed
    reads for BOTH the co-assembly (full depth) and the mapping arm (subsampled).
========================================================================================
*/

nextflow.enable.dsl = 2

include { FASTP             } from './modules/fastp'
include { COMPUTE_MIN_DEPTH } from './modules/compute_min_depth'
include { SUBSAMPLE         } from './modules/subsample'
include { COASSEMBLY        } from './modules/coassembly'
include { GENOMAD           } from './modules/genomad'
include { FILTER_VIRAL      } from './modules/filter_viral'
include { EXTRACT           } from './modules/extract'
include { DEREPLICATE       } from './modules/dereplicate'
include { BOWTIE2_INDEX     } from './modules/bowtie2_index'
include { BOWTIE2_MAP       } from './modules/bowtie2_map'
include { COVERM            } from './modules/coverm'

// ── Help ────────────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    ============================================
     COASSEMBLY vOTU PIPELINE
    ============================================
    Usage:
      nextflow run main.nf -profile viking2 --samplesheet samplesheet.csv --outdir results

    Required:
      --samplesheet   CSV: sample_id,raw_r1,raw_r2
      --outdir        Output directory
      --genomad_db    Path to geNomad database

    Key params (defaults reproduce the glucose-virome methodology):
      --min_reads             Subsample depth. If unset, auto-computed as the
                              shallowest trimmed sample's read-pair count.
      --fastp_disable_quality Disable fastp quality filtering (default ${params.fastp_disable_quality};
                              set true to match the exact glucose run on clean reads)
      --fastp_min_length      fastp min read length (default ${params.fastp_min_length})
      --spades_kmers          SPAdes k-mers (default ${params.spades_kmers})
      --genomad_min_score     geNomad min score (default ${params.genomad_min_score})
      --cluster_min_ani       vOTU ANI threshold (default ${params.cluster_min_ani})
      --cluster_min_tcov      vOTU tcov threshold (default ${params.cluster_min_tcov})
    """.stripIndent()
}
if (params.help) { helpMessage(); exit 0 }

// ── Validation ──────────────────────────────────────────────────────────────
if (!params.samplesheet) error "Missing --samplesheet <path/to/samplesheet.csv>"
if (!params.genomad_db)   error "Missing --genomad_db <path>"
if (!file(params.genomad_db).exists()) error "geNomad database not found: ${params.genomad_db}"

log.info """
============================================
 COASSEMBLY vOTU PIPELINE
============================================
Samplesheet     : ${params.samplesheet}
Output dir      : ${params.outdir}
geNomad DB      : ${params.genomad_db}
fastp quality   : ${params.fastp_disable_quality ? 'DISABLED (glucose mode)' : 'enabled'}
Subsample depth : ${params.min_reads ? params.min_reads : 'auto (shallowest sample)'}
vOTU thresholds : ${params.cluster_min_ani}% ANI / ${params.cluster_min_tcov}% tcov
============================================
"""

workflow {

    // ── Parse samplesheet: raw reads only ───────────────────────────────────
    raw_reads = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { r -> tuple(r.sample_id, file(r.raw_r1), file(r.raw_r2)) }

    // ── QC: trim once, use for everything downstream ────────────────────────
    FASTP( raw_reads )
    trimmed = FASTP.out.reads    // [sample_id, r1_trimmed, r2_trimmed]

    // ── Determine subsample depth (from TRIMMED reads) ──────────────────────
    if (params.min_reads) {
        min_depth = Channel.value(params.min_reads as Integer)
    } else {
        COMPUTE_MIN_DEPTH( trimmed.map { id, r1, r2 -> r1 }.collect() )
        min_depth = COMPUTE_MIN_DEPTH.out.depth.map { it.text.trim() as Integer }
    }

    // ── Co-assembly arm: pool all trimmed reads (full depth) ────────────────
    trimmed_r1 = trimmed.map { id, r1, r2 -> r1 }
    trimmed_r2 = trimmed.map { id, r1, r2 -> r2 }
    COASSEMBLY( trimmed_r1.collect(), trimmed_r2.collect() )

    GENOMAD( COASSEMBLY.out.assembly )
    FILTER_VIRAL( GENOMAD.out.summary )
    EXTRACT( COASSEMBLY.out.assembly, FILTER_VIRAL.out.list )
    DEREPLICATE( EXTRACT.out.fna )
    BOWTIE2_INDEX( DEREPLICATE.out.reps )

    // ── Mapping arm: subsample trimmed reads per sample ─────────────────────
    SUBSAMPLE( trimmed.combine(min_depth) )

    map_input = BOWTIE2_INDEX.out.index
        .combine( SUBSAMPLE.out.reads )
    // shape: [index_dir, index_prefix, sample_id, r1, r2]

    BOWTIE2_MAP( map_input )

    // ── Collect all BAMs → single CoverM table ──────────────────────────────
    all_bams = BOWTIE2_MAP.out.bam.map { id, bam, bai -> bam }.collect()
    all_bais = BOWTIE2_MAP.out.bam.map { id, bam, bai -> bai }.collect()

    COVERM( all_bams, all_bais )
}

workflow.onComplete {
    log.info """
    ============================================
     PIPELINE ${workflow.success ? 'COMPLETED' : 'FAILED'}
    ============================================
    Duration    : ${workflow.duration}
    Work dir    : ${workflow.workDir}
    Exit status : ${workflow.exitStatus}
    Results     : ${params.outdir}
      - fastp_reports/
      - coassembly/contigs.fasta
      - genomad_coassembly/
      - viral_filtering/stringent_virus.fna
      - viral_clustering/stringent_representative_viral_sequences.fna  (vOTUs)
      - bam_files/stringent_bam_files/
      - coverm/coverm_stringent_vOTU_table.tsv
    ============================================
    """.stripIndent()
}
