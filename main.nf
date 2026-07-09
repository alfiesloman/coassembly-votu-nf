#!/usr/bin/env nextflow

/*
========================================================================================
    COASSEMBLY vOTU PIPELINE
========================================================================================
    Author: Alfie Sloman
    Co-assembly -> geNomad -> stringent filter -> extract -> dereplicate (vOTUs)
    -> subsample -> map -> CoverM abundance table

    Reproduces the glucose-virome co-assembly workflow as run on Viking2.
    Assembly uses full TRIMMED reads; quantification uses SUBSAMPLED-from-raw reads.
========================================================================================
*/

nextflow.enable.dsl = 2

include { SUBSAMPLE      } from './modules/subsample'
include { COASSEMBLY     } from './modules/coassembly'
include { GENOMAD        } from './modules/genomad'
include { FILTER_VIRAL   } from './modules/filter_viral'
include { EXTRACT        } from './modules/extract'
include { DEREPLICATE    } from './modules/dereplicate'
include { BOWTIE2_INDEX  } from './modules/bowtie2_index'
include { BOWTIE2_MAP    } from './modules/bowtie2_map'
include { COVERM         } from './modules/coverm'

// ── Help ────────────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    ============================================
     COASSEMBLY vOTU PIPELINE
    ============================================
    Usage:
      nextflow run main.nf -profile viking2 --samplesheet samplesheet.csv --outdir results

    Required:
      --samplesheet   CSV: sample_id,raw_r1,raw_r2,trimmed_r1,trimmed_r2
      --outdir        Output directory
      --genomad_db    Path to geNomad database

    Key params (defaults reproduce the glucose-virome run):
      --min_reads          Subsample depth (default ${params.min_reads})
      --spades_kmers       SPAdes k-mers (default ${params.spades_kmers})
      --genomad_min_score  geNomad min score (default ${params.genomad_min_score})
      --cluster_min_ani    vOTU ANI threshold (default ${params.cluster_min_ani})
      --cluster_min_tcov   vOTU tcov threshold (default ${params.cluster_min_tcov})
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
Subsample depth : ${params.min_reads}
vOTU thresholds : ${params.cluster_min_ani}% ANI / ${params.cluster_min_tcov}% tcov
============================================
"""

workflow {

    // ── Parse samplesheet into two channels off the same rows ───────────────
    rows = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)

    // raw reads → subsampling → mapping
    raw_reads = rows.map { r ->
        tuple(r.sample_id, file(r.raw_r1), file(r.raw_r2))
    }

    // trimmed reads → co-assembly (full depth)
    trimmed_r1 = rows.map { r -> file(r.trimmed_r1) }
    trimmed_r2 = rows.map { r -> file(r.trimmed_r2) }

    // ── Co-assembly arm: pool all trimmed reads ─────────────────────────────
    COASSEMBLY( trimmed_r1.collect(), trimmed_r2.collect() )

    GENOMAD( COASSEMBLY.out.assembly )
    FILTER_VIRAL( GENOMAD.out.summary )
    EXTRACT( COASSEMBLY.out.assembly, FILTER_VIRAL.out.list )
    DEREPLICATE( EXTRACT.out.fna )
    BOWTIE2_INDEX( DEREPLICATE.out.reps )

    // ── Mapping arm: subsample raw reads per sample ─────────────────────────
    SUBSAMPLE( raw_reads )

    // index (single value) × each subsampled sample → per-sample map jobs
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
      - coassembly/contigs.fasta
      - genomad_coassembly/
      - viral_filtering/stringent_virus.fna
      - viral_clustering/stringent_representative_viral_sequences.fna  (vOTUs)
      - bam_files/stringent_bam_files/
      - coverm/coverm_stringent_vOTU_table.tsv
    ============================================
    """.stripIndent()
}
