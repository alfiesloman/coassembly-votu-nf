# coassembly-votu-nf

Soil virome **co-assembly → vOTU abundance** pipeline, ported from the glucose-virome
SLURM scripts as run on Viking2. Reproduces the 1,654-vOTU stringent catalogue and the
CoverM abundance table.

## Pipeline

```
samplesheet (sample_id, raw_r1, raw_r2, trimmed_r1, trimmed_r2)
   │
   ├── trimmed reads ──collect()──► COASSEMBLY (SPAdes metaviral, --only-assembler, k21-77)
   │                                    │
   │                                 GENOMAD (min-score 0.7, min-genes 1)
   │                                    │
   │                                 FILTER_VIRAL (R, Tisza & Bhatt 2024 thresholds)
   │                                    │
   │                                 EXTRACT (seqtk subseq)
   │                                    │
   │                                 DEREPLICATE (blastn → blastani → cluster.py, 95 ANI / 85 tcov)
   │                                    │
   │                                 BOWTIE2_INDEX
   │                                    │
   └── raw reads ──► SUBSAMPLE ─────────┤   (index .combine() each subsampled sample)
                     (seqtk -s100,       ▼
                      min_reads)     BOWTIE2_MAP (--sensitive --no-unal) → per-sample BAM
                                         │
                                     collect() all BAMs
                                         ▼
                                     COVERM (95% id / 75% aln) → coverm_stringent_vOTU_table.tsv
```

**Key design point:** assembly uses full **trimmed** reads (max depth for rare-virus
recovery); quantification uses **subsampled-from-raw** reads (depth-normalised). These
are two independent read products of the same raw input — reflected in the samplesheet's
two read-pair columns.

## Software provisioning (hybrid, exactly as the original scripts)

| Process | Provisioning |
|---|---|
| SUBSAMPLE | module `seqtk/1.3-GCC-11.3.0` |
| COASSEMBLY | module `SPAdes/3.15.2-GCC-10.2.0-Python-2.7.18` |
| GENOMAD | conda env `genomad` |
| FILTER_VIRAL | module `R/4.5.2-gfbf-2025b` + `R-bundle-CRAN/2025.11-foss-2025b` |
| EXTRACT | module `seqtk/1.3-GCC-11.3.0` |
| DEREPLICATE | module `Biopython/1.84-gfbf-2024a` + `BLAST+/2.14.1-gompi-2023a` |
| BOWTIE2_INDEX / MAP | module `Bowtie2/2.5.4-GCC-14.2.0` + `SAMtools/1.22.1-GCC-14.2.0` |
| COVERM | conda env `coverm` + module `SAMtools/1.20-GCC-13.2.0` |

For the `module` directive to work, Nextflow must be able to run `module load`. On Viking2
this needs the Lmod shell functions available to the job — see "Modules directive" below.

## Usage

```bash
# 1. build the samplesheet from your raw + trimmed dirs
bash make_samplesheet.sh > samplesheet.csv

# 2. (optional) Tower
export TOWER_ACCESS_TOKEN="..."

# 3. run
bash run_pipeline.sh -s samplesheet.csv -o results_run1 -with-tower
# resume:
bash run_pipeline.sh -r -s samplesheet.csv -o results_run1
```

Dry run to preview the command: `bash run_pipeline.sh -n`.

## Reproducibility parameters (defaults = the original run)

- `--min_reads 7276253` — subsample depth (shallowest sample, AS-48-V-203). **Dataset-specific**; recompute for a new dataset.
- `--spades_kmers 21,33,55,77`
- `--spades_mem_gb 240` — memory handed to `spades.py`, kept below the 256 GB SLURM request for OOM headroom.
- `--spades_workdir /mnt/scratch/users/as3243/nextflow_spades` — persistent SPAdes state dir (see below).
- `--genomad_min_score 0.7`, `--genomad_min_genes 1`
- `--cluster_min_ani 95`, `--cluster_min_qcov 0`, `--cluster_min_tcov 85`
- `--coverm_min_id 95`, `--coverm_min_aln 75`

## Notes / caveats

- **Modules directive:** if `module load` isn't found in the job shell, add
  `beforeScript = 'source /etc/profile.d/lmod.sh'` (or the Viking equivalent) to the
  relevant process blocks, or set `NXF_ENABLE_MODULES`. Test one module process first.
- **`-only-assembler`:** matches the original (reads are pre-trimmed; error correction skipped).
- **Stringent track only** — the original run produced only the stringent catalogue.
  A relaxed track can be added as a parallel branch if needed.
- The co-assembly step is heavy (256 GB / 32 CPU / 48 h). It has `maxRetries = 1` to avoid
  burning a second 48 h slot on a non-transient failure.

### SPAdes checkpoint / restart

SPAdes writes its own stage checkpoints and can resume a part-finished assembly with
`--restart-from last`. Nextflow, by contrast, runs each task attempt in a *fresh* work dir,
so a naive retry would restart SPAdes from zero. To preserve the manual
"resubmit → carries on" behaviour, the COASSEMBLY process writes SPAdes state to a
**persistent** dir outside the Nextflow work tree:

- `spades_workdir/<sessionId>/` — one subdir per pipeline run (keyed on Nextflow session id).
- On launch the process checks for `params.txt` there. If present (a prior attempt got
  part-way), it resumes with `--restart-from last`; otherwise it starts fresh.
- On success, `contigs.fasta` + `spades.log` are copied back into the Nextflow work dir and
  published to `results/coassembly/`.

**What this protects against:** node death, preemption, cancellation, or a Nextflow retry
mid-assembly — SPAdes picks up from the last completed k-mer stage instead of redoing hours
of work.

**What it does *not* fully protect against:** a hard OOM-kill or timeout that corrupts the
stage being written. `--restart-from last` then errors or falls back to an earlier clean
stage. (Same limitation as running SPAdes by hand.) The `spades_mem_gb` headroom reduces
OOM risk.

**Housekeeping:** because the state dir lives outside Nextflow's management, it is *not*
auto-cleaned. Two consequences:
- To force a genuinely fresh co-assembly (not a resume), delete
  `spades_workdir/<sessionId>/` first, or the process will try to resume it.
- Old session subdirs linger after successful runs — delete them manually to reclaim scratch.
- A plain `-resume` of a *successful* run caches the whole COASSEMBLY task (Nextflow level),
  so SPAdes isn't even invoked — the state dir is only consulted when the task actually runs.
