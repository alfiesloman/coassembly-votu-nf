# Testing the pipeline

Validate the plumbing cheaply before committing a real 27-sample / 48 h co-assembly.
Work through the tiers in order — each catches a different class of problem.

## Prerequisites (every run)

```bash
module load Java/21.0.2           # Nextflow needs Java 17-24
bash make_samplesheet.sh > samplesheet.csv   # NOTE the redirect — writes the file
wc -l samplesheet.csv             # expect 28 lines (header + 27 samples)
```

## Build a 3-sample test samplesheet (across timepoints)

Pick one sample per timepoint so the co-assembly pools varied input and geNomad
has something to find (T0, 48 h, 96 h):

```bash
head -1 samplesheet.csv > test_samplesheet.csv
grep -E "AS-TO-V-1,|AS-48-V-101,|AS-96-V-101," samplesheet.csv >> test_samplesheet.csv
cat test_samplesheet.csv    # header + 3 rows
```

## Tier 0 — stub run (minutes, no real tools)

Confirms the samplesheet parses, the DAG builds, channels connect, and jobs submit
to SLURM. No SPAdes/geNomad/etc. actually run.

```bash
nextflow run main.nf -profile viking2 \
  --samplesheet test_samplesheet.csv \
  --genomad_db /mnt/scratch/projects/biol-soilv-2024/databases/genomad_db \
  --outdir test_stub -stub-run
```

Expect all 9 processes green and `PIPELINE COMPLETED`. If it dies here it's a wiring /
path / submission problem, not a tool problem.

## Tier 1 — small real run (the important test)

Runs the actual tools on 3 samples with shrunken resources and a tiny subsample depth,
so it finishes in ~30-60 min instead of days. `test_resources.config` caps the
co-assembly so it schedules on a modest allocation instead of a full node.

```bash
export TOWER_ACCESS_TOKEN="..."   # optional, for the web timeline

nextflow run main.nf -profile viking2 -c test_resources.config \
  --samplesheet test_samplesheet.csv \
  --genomad_db /mnt/scratch/projects/biol-soilv-2024/databases/genomad_db \
  --outdir test_run \
  --min_reads 100000 \
  -with-tower
```

### What "it worked" looks like
- `test_run/coassembly/contigs.fasta` exists and is non-empty
- `test_run/viral_clustering/stringent_representative_viral_sequences.fna` exists
  (few or even zero vOTUs on 3 samples is fine — you're testing plumbing, not yield)
- `test_run/coverm/coverm_stringent_vOTU_table.tsv` has your 3 samples as columns
- all 9 processes green in the Tower timeline / `test_run/pipeline_info/`

## Tier 2 — restart test (verify SPAdes resume)

The part that couldn't be tested off-cluster. Start the co-assembly, kill it, resume,
and confirm SPAdes picks up rather than restarting.

```bash
# start Tier 1, then a few minutes into COASSEMBLY find the job and cancel it:
squeue -u as3243
scancel <coassembly_jobid>

# resume — same command + -resume
nextflow run main.nf -profile viking2 -c test_resources.config \
  --samplesheet test_samplesheet.csv \
  --genomad_db /mnt/scratch/projects/biol-soilv-2024/databases/genomad_db \
  --outdir test_run --min_reads 100000 -resume
```

Then check the co-assembly task's log for the resume message:

```bash
grep -r "Existing SPAdes state found" test_run/../work/ 2>/dev/null || \
  find . -name '.command.log' -path '*work*' | xargs grep -l "restart-from last" 2>/dev/null
```

You want to see **"Existing SPAdes state found ... resuming (--restart-from last)"**
rather than "starting fresh co-assembly".

## Common first-run issues

- **`Cannot find Java`** → `module load Java/21.0.2` (or the wrapper `run_pipeline.sh`).
- **`No such file: samplesheet.csv`** → you forgot the `>` redirect on make_samplesheet.sh.
- **`module: command not found` inside a job** → Lmod not sourced in the batch shell.
  Add to `conf/viking2.config`:
  `process.beforeScript = 'source /etc/profile.d/lmod.sh'` (or Viking's equivalent path).
- **conda env not found** (`genomad` / `coverm`) → check `conda env list`; the process
  `conda` directive must match an env name resolvable from the launch environment.
- **input file name collision** → only happens if two samplesheet columns point at the
  same file; your real R1/R2 have distinct names so this won't occur.

## Cleanup between tests

```bash
rm -rf test_stub test_run work .nextflow*
rm -rf /mnt/scratch/users/as3243/nextflow_spades/*   # persistent SPAdes state dirs
```
