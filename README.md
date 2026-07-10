# coassembly-votu-nf

Soil virome **QC → co-assembly → vOTU abundance** pipeline for Viking2 (SLURM).
Takes raw paired-end reads and produces a dereplicated vOTU catalogue plus a
per-sample CoverM abundance table, via a single co-assembly of all samples.

Originally built to reproduce a glucose-virome analysis; now generalised so it can be
pointed at any new experiment's raw reads.

## Pipeline

```
samplesheet (sample_id, raw_r1, raw_r2)
   |
   v
 FASTP (per sample, adapter trim)  ----------->  trimmed reads
   |                                                 |
   |-- trimmed --collect()--> COASSEMBLY (SPAdes metaviral, --only-assembler, k21-77)
   |                              |
   |                           GENOMAD (min-score 0.7, min-genes 1)
   |                              |
   |                           FILTER_VIRAL (R, Tisza & Bhatt 2024 thresholds)
   |                              |
   |                           EXTRACT (seqtk subseq)
   |                              |
   |                           DEREPLICATE (blastn -> blastani -> cluster.py, 95 ANI / 85 tcov)
   |                              |
   |                           BOWTIE2_INDEX
   |                              |
   |-- trimmed --> COMPUTE_MIN_DEPTH --> subsample depth (or --min_reads override)
   |                              |
   |-- trimmed --> SUBSAMPLE ------|   (index .combine() each subsampled sample)
   |               (seqtk -s100)   v
   |                          BOWTIE2_MAP (--sensitive --no-unal) -> per-sample BAM
   |                               |
   |                          collect() all BAMs
   |                               v
   |                          COVERM (95% id / 75% aln) -> coverm_stringent_vOTU_table.tsv
```

**Key design points**
- **Integrated QC.** fastp runs first; the trimmed reads feed *both* the co-assembly
  (full depth) and the mapping arm (subsampled). One entry point: raw reads.
- **Assembly vs quantification.** The co-assembly uses all trimmed reads at full depth
  (best for recovering rare viruses). Mapping uses reads subsampled to the shallowest
  sample's depth, so cross-sample abundances are depth-normalised and comparable.
- **Auto depth.** The subsample depth is computed automatically from the trimmed reads
  unless `--min_reads` is given.

## Quick start

```bash
module load Java/21.0.2                      # Nextflow needs Java 17-24
bash make_samplesheet.sh <raw_reads_dir> > samplesheet.csv

nextflow run main.nf -profile viking2 \
  --samplesheet samplesheet.csv \
  --genomad_db /mnt/scratch/projects/biol-soilv-2024/databases/genomad_db \
  --outdir my_run
```

`make_samplesheet.sh` expects files named `SAMPLE_R1_001.fastq.gz` / `SAMPLE_R2_001.fastq.gz`.

## Software provisioning (hybrid)

| Process | Provisioning |
|---|---|
| FASTP | module `fastp/0.23.4-GCC-13.2.0` |
| COMPUTE_MIN_DEPTH | (bash only) |
| SUBSAMPLE | module `seqtk/1.3-GCC-11.3.0` |
| COASSEMBLY | module `SPAdes/3.15.2-GCC-10.2.0-Python-2.7.18` |
| GENOMAD | conda env `genomad` |
| FILTER_VIRAL | module `R/4.5.2-gfbf-2025b` + `R-bundle-CRAN/2025.11-foss-2025b` |
| EXTRACT | module `seqtk/1.3-GCC-11.3.0` |
| DEREPLICATE | module `Biopython/1.84-gfbf-2024a` + `BLAST+/2.14.1-gompi-2023a` |
| BOWTIE2_INDEX / MAP | module `Bowtie2/2.5.4-GCC-14.2.0` + `SAMtools/1.22.1-GCC-14.2.0` |
| COVERM | conda env `coverm` + module `SAMtools/1.20-GCC-13.2.0` |

For `module load` to work inside jobs, Lmod must be available to the batch shell. If a
module process fails with "module: command not found", add to `conf/viking2.config`:
`process.beforeScript = 'source /etc/profile.d/lmod.sh'` (or the Viking equivalent).

## Parameters

| Param | Default | Notes |
|---|---|---|
| `--samplesheet` | -- | required; `sample_id,raw_r1,raw_r2` |
| `--genomad_db` | project path | required |
| `--outdir` | `results` | |
| `--min_reads` | `null` (auto) | subsample depth; set to reproduce a specific run |
| `--fastp_disable_quality` | `false` | quality filtering ON by default; set `true` to match the exact glucose run on clean (Q35+) reads |
| `--fastp_disable_polyg` | `true` | poly-G trimming off (as in the glucose run) |
| `--fastp_min_length` | `50` | fastp min read length |
| `--spades_kmers` | `21,33,55,77` | |
| `--spades_mem_gb` | `240` | memory handed to SPAdes; kept below the 256 GB SLURM request |
| `--genomad_min_score` | `0.7` | |
| `--genomad_min_genes` | `1` | |
| `--cluster_min_ani` | `95` | vOTU ANI (MIUViG) |
| `--cluster_min_qcov` | `0` | |
| `--cluster_min_tcov` | `85` | vOTU tcov (MIUViG) |
| `--coverm_min_id` | `95` | mapping identity filter |
| `--coverm_min_aln` | `75` | mapping aligned-length filter |

## Setup for a new user (e.g. running on a different Viking account)

The pipeline has account-specific paths and assumes two conda envs exist. A new user must
change these before running -- everything else is portable.

**1. Paths in `nextflow.config`** -- repoint from `as3243` to your own scratch:
- `workDir` -> `/mnt/scratch/users/<you>/nextflow_work`
- `spades_workdir` param -> `/mnt/scratch/users/<you>/nextflow_spades`
- conda `cacheDir` (in `nextflow.config` *and* `conf/viking2.config`) -> your scratch

**2. Conda envs** -- the pipeline references envs named `genomad` and `coverm`. Create your
own with matching tool versions, or the `conda` directives won't resolve:
```bash
# versions used in the reference run -- confirm against `conda list` before publishing:
#   geNomad  <VERSION>
#   CoverM   <VERSION>
conda create -n genomad -c bioconda genomad=<VERSION>
conda create -n coverm  -c bioconda coverm=<VERSION>
```
(A more robust option is to ship `envs/*.yml` specs and point the `conda` directives at the
files instead of bare names, so Nextflow builds the envs reproducibly. Not yet done.)

**3. Databases** -- `genomad_db` points at the shared project dir
`/mnt/scratch/projects/biol-soilv-2024/databases/`. If you're on the same project account
you can read it directly; otherwise point `--genomad_db` at your own copy.

**4. Tower token** -- `run_pipeline.sh` and the config read `TOWER_ACCESS_TOKEN` from the
environment. Export your own (`export TOWER_ACCESS_TOKEN=...`, ideally in `~/.bashrc`) or
run without `-with-tower`. Do not hardcode it.

**5. Validate before a real run** -- always `-stub-run` first on your account (see below).
It surfaces any unset path or missing conda env in minutes.

## Testing

See `TESTING.md` for the full protocol. In short:
1. **Stub run** (`-stub-run`) -- checks wiring, paths, SLURM submission; no real tools.
2. **Small real run** -- 3 samples, `-c test_resources.config`, exercises the actual tools.
3. **Restart test** -- cancel the co-assembly mid-run, resume, confirm SPAdes resumes.

## Notes / caveats

- **Stringent track only** -- the reference run produced only the stringent catalogue.
- **SPAdes checkpoint/restart** -- the co-assembly writes state to a persistent dir
  (`spades_workdir/<sessionId>/`) so a killed/preempted run resumes with
  `--restart-from last` instead of restarting. This dir is *not* auto-cleaned: delete
  `spades_workdir/<sessionId>/` to force a genuinely fresh assembly, and sweep old session
  dirs off scratch periodically.
- **Reproducing the glucose run** is not bit-for-bit under the integrated-QC pipeline:
  glucose was assembled from separately-trimmed reads and mapped from *raw*-subsampled
  reads, whereas this pipeline maps from *trimmed*-subsampled reads. Future experiments use
  this (cleaner, more consistent) method. To approximate the glucose behaviour, pass
  `--fastp_disable_quality true`.
- **`-resume`** re-uses cached successful tasks -- crucial for not re-running the 48 h
  co-assembly to debug a downstream step. `cleanup = false` keeps the work dir so resume
  works; set `true` only once a full run is confirmed good.

### SPAdes checkpoint / restart

SPAdes writes its own stage checkpoints and can resume with `--restart-from last`. Nextflow
runs each task attempt in a fresh work dir, so to preserve that, the COASSEMBLY process
writes SPAdes state to a persistent dir outside the work tree
(`spades_workdir/<sessionId>/`). On launch it checks for `params.txt` there and resumes if
present, else starts fresh; on success it copies `contigs.fasta` back into the Nextflow work
dir. This protects against node death, preemption, cancellation, and Nextflow retries. It
does *not* fully protect against a hard OOM/timeout that corrupts the stage being written --
the `spades_mem_gb` headroom reduces that risk.
