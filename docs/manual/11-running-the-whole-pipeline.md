# 11. Running the whole pipeline

## What it does

`run_pipeline.py` runs a folder of read pairs through five modules in one command, with no windows:

1. [Reads filtering](04-reads-filtering.md)
2. [De novo assembly](06-de-novo-assembly.md)
3. [Genotyping](05-genotyping.md)
4. [Annotation](07-annotation.md) of the genome that assembly made
5. [SNP calling](08-snp-calling.md) against that genome, which finds the variation within the sample

It takes each sample through all five before it starts the next. Each module does exactly what its window
does, so its chapter explains its results.

It is made for large batches, for clusters and for scripts. If a run is stopped, by a cluster's time limit
for example, you can [resume it](#resuming-a-run) where it left off.

ENA submission isn't part of the run: it publishes data, so it stays a [deliberate step](09-ena-submission.md).

## Before you start

- **The reads:** uncompressed FASTQ pairs, all in one folder, each pair [named as GRACy
  expects](03-launching-and-the-gui.md#how-read-files-are-paired). Each pair is a sample. Use the raw reads:
  the run filters them itself.
- **The host genome's bowtie2 index**, to remove human reads ([chapter
  4](04-reads-filtering.md#host-reference-bowtie2-index)). Without one, you must say so with
  `--no-host-removal`.
- **Names:** the output folder and the samples need [plain
  names](03-launching-and-the-gui.md#naming-output-folders-and-samples), without spaces.
- **Time:** each test sample took about 11 minutes with 8 threads, nearly all of it in assembly and
  annotation. Real samples can take much longer.
- **Memory:** as for [assembly](06-de-novo-assembly.md#threads-and-memory), which needs the most.

You don't need a graphical desktop.

## Walkthrough

This runs both test samples through the whole pipeline, stops the run part way, as a cluster's time limit
would, and then resumes it. The two parts took 12 and 10 minutes.

1. In a terminal, go to your GRACy folder, and start the run:

   ```bash
   src/condaApp/bin/python src/scripts/run_pipeline.py \
       --reads /home/ana/GRACy/testDataset/reads --out /home/ana/hcmv/pipeline \
       --no-host-removal --threads 8 --memory-gb 8
   ```

   The test reads have no human reads in them, so this uses `--no-host-removal`. Each stage starts with a
   line such as:

   ```
   === merlinVar: reads filtering ===
   ```

   with the module's own messages after it.

2. When `=== merlin: assembly ===` appears, `merlinVar` has finished all five stages. Press **Ctrl-C** to
   stop the run. Python prints several lines that end in `KeyboardInterrupt`: that is normal.
3. Give the same command again, with `--resume` at the end:

   ```bash
   src/condaApp/bin/python src/scripts/run_pipeline.py \
       --reads /home/ana/GRACy/testDataset/reads --out /home/ana/hcmv/pipeline \
       --no-host-removal --threads 8 --memory-gb 8 --resume
   ```

   It says what it kept and what is left:

   ```
   Resuming the run in /home/ana/hcmv/pipeline: 6 finished stages kept.
   To run: merlin (assembly, genotyping, annotation, SNP calling)
   ```

   `merlin`'s assembly starts again from its beginning.

4. When it ends, it prints the run summary:

   ```
   merlinVar  reads filtering  ok
   merlinVar  assembly         ok
   merlinVar  genotyping       ok
   merlinVar  annotation       warnings (72 pseudogenes: RL12, RL13, TRS1, …; 1 incomplete gene: RL11; 5 shortened genes: IRS1, UL130, UL133, UL34, US22)
   merlinVar  SNP calling      ok
   merlin     reads filtering  ok
   merlin     assembly         ok
   merlin     genotyping       ok
   merlin     annotation       warnings (1 pseudogene: UL128)
   merlin     SNP calling      ok
   ```

Every stage completed. The warnings are those that [chapter 7's walkthrough](07-annotation.md#walkthrough)
explains: `merlinVar` isn't a real virus, and `UL128` is broken in Merlin. Against its own genome,
`merlinVar` has 22 SNPs, all in the repeats or near the ends ([chapter
8](08-snp-calling.md#snps-against-the-samples-own-genome)), and `merlin` has none.

## Settings

| Option | What it does |
|:-----|:--------------|
| `--reads` | The folder of read pairs. Required. |
| `--out` | The output folder. It must be new or empty, unless you are [resuming a run](#resuming-a-run). Required. |
| `--host-index` | The host genome's bowtie2 index: the path of its files without `.1.bt2` and the rest, such as `/ref/GRCh38/GRCh38`. |
| `--no-host-removal` | Keep the host reads. Give this or `--host-index`. |
| `--threads` | How many processor cores every stage uses. 8 if not given. |
| `--memory-gb` | Assembly's memory limit, in GB: at least 4, and 16 if not given. It [doesn't cover every step](06-de-novo-assembly.md#threads-and-memory). |
| `--adapter1`, `--adapter2` | The adapters to trim, each at least 6 bases. Give both or neither; if they are the same, give it twice. If not given, they are detected. |
| `--poly-g` | Whether to trim [poly-G tails](04-reads-filtering.md#poly-g-trimming): `auto` decides for each sample from its reads, `on` or `off` for every sample. `auto` if not given. Each sample's reads filtering log says what was decided. |
| `--assembly-template` | A conf whose assembly settings every sample uses ([chapter 6](06-de-novo-assembly.md#the-conf-file)). GRACy's own if not given. |
| `--genotyping-db` | The genotyping k-mer database ([chapter 5](05-genotyping.md#the-k-mer-database)). GRACy's own if not given. |
| `--resume` | Carry on the run in `--out`. See [below](#resuming-a-run). |
| `--allow-version-change` | With `--resume`: carry on even though GRACy has been updated since the run started. |

Everything else is as each module's window starts:

- **Reads filtering:** trimming, deduplication and the Merlin alignment on; renaming off.
- **Assembly:** the deduplicated reads assemble, and the reads before deduplication fill the gaps.
- **Genotyping:** the reads before deduplication, minimum number of reads 10, minimum genotype share 0.01.
- **Annotation:** the genome that assembly made.
- **SNP calling:** the reads before deduplication, against the sample's own genome and annotation, with base
  quality cutoff 30 and deduplication.

Every input is checked before anything runs. If any check fails, the problems are listed, and nothing is
written.

## Outputs

Everything goes in the output folder:

| File | What it is |
|:-----|:--------------|
| `run_settings.txt` | Every value used, the GRACy version, the tool versions, and the command. |
| `run_table.tsv` | The whole run at a glance: a row for each sample, a column for each stage. Start here. See [below](#the-run-table). |
| `run_summary.tsv` | How each stage of each sample ended. See [below](#the-run-summary). |
| `run_state.jsonl` | GRACy's own record of the run, which `--resume` needs. Don't edit or delete it. |
| A folder for each stage | What that module's window would have written, with its own `batch_summary.txt`. |

Read each stage folder as the module's chapter explains:

| Folder | What to look at first |
|:-----|:--------------|
| `1_readsFiltering` | The [summary table and coverage plots](04-reads-filtering.md#reading-the-results). |
| `2_assembly` | Each sample's genome, `<sample>_genome.fasta` ([chapter 6](06-de-novo-assembly.md#outputs)). |
| `3_genotyping` | Each sample's [ID card](05-genotyping.md#the-id-card). |
| `4_annotation` | The [warnings file](07-annotation.md#the-warnings-file) of each genome. |
| `5_snpCalling/<sample>` | The [SNP table](08-snp-calling.md#the-snp-table), against the sample's own genome. |

`run_settings.txt` is the record to keep with your results: it says exactly what was run, and with which
version of GRACy and of every tool.

### The run table

`run_table.tsv` has a row for each sample and a column for each stage. A spreadsheet program shows it best.
Each cell gives how the stage ended, in the words [below](#the-run-summary), then its main figures in square
brackets:

| Stage | Figures |
|:-----|:--------------|
| Reads filtering | The reads you gave, the share removed as host, the reads kept, and those left after deduplication. |
| Assembly | The genome's length, and how many of its bases are unknown (`N`). |
| Genotyping | The [average coverage](05-genotyping.md), how much of Merlin the reads cover, and how many genes have a genotype. |
| Annotation | None: its warnings say what to check. |
| SNP calling | The number of SNPs, in genes or not. |

For example, an assembly's cell might read `warnings (1 gap left open) [235,102 bp, 1,250 unknown (N)]`.

After the stages, a column for each says where its log is in the output folder, so you can find the detail.

The table is rewritten as each stage ends. Every sample is in it from the start: an empty cell is a stage that
hasn't finished.

### The run summary

`run_summary.tsv` has a line for each stage of each sample, as the run prints at its end. It is rewritten
as each stage ends, so you can read it while the run goes on. Each stage ends in one of four ways:

| Result | What it means |
|:-----|:--------------|
| `ok` | The stage completed. |
| `warnings (…)` | It completed, with warnings to check. The module's chapter explains them. |
| `FAILED (…)` | It failed, for the reason given. [Chapter 10](10-troubleshooting.md#when-a-sample-fails) says where to look. |
| `skipped (…)` | It didn't run, for the reason given, such as `skipped (assembly FAILED)`. |

A sample that fails a stage skips only the stages that need it: genotyping still runs after a failed
assembly, for example. The other samples carry on.

A sample with no HCMV reads, such as a negative control, gets a warning from reads filtering, and its other
stages are `skipped (no reads match HCMV)`. If filtering leaves no reads at all, they are `skipped (no reads
left after filtering)`.

The exit code is 0 if every sample completed every stage (warnings allowed), not counting those two kinds
of skipped stage, and 1 otherwise. A script can check it.

## Resuming a run

If a run was stopped, by a cluster's time limit for example, or some samples failed, give the same command
again with `--resume`:

```bash
src/condaApp/bin/python src/scripts/run_pipeline.py --reads /data/raw --out /data/results \
    --host-index /ref/GRCh38/GRCh38 --threads 16 --memory-gb 32 --resume
```

**First check that the old job has really ended.** GRACy refuses to start if another run is using the folder.
But some shared filesystems don't show it a run on another node, and a tool can outlive the GRACy that
started it.

GRACy prints what it kept and what is left, then carries on:

- Stages that finished are kept, with or without warnings.
- Stages that never finished run first. Those that failed run again after them, with the stages that were
  waiting for them.
- A stage always runs from its beginning, so an assembly that was stopped halfway starts again. What the
  earlier attempt left for that sample and stage is deleted first.
- If you add samples to the reads folder, they run too.

The summaries and the exit code cover the whole run. With `--resume`, a new or empty folder starts a new run,
and a finished run only prints its summary. So a job script can always include it.

### When it refuses

It says why, and changes nothing, if:

- **A setting is different**: the host index or `--no-host-removal`, the adapters, `--poly-g`, the genotyping
  database or the assembly template. Only `--threads` and `--memory-gb` can change. To use other settings, start
  a new run in a new folder. A run started before `--poly-g` existed trimmed no poly-G tails: carry it on with
  `--poly-g off`.
- **A kept sample's reads have changed size**, or the reads of a sample that still needs filtering are gone.
  After a sample's filtering, its raw reads are no longer needed.
- **GRACy has been updated since.** The samples wouldn't all be made by the same version. Go back to the
  version it names, or add `--allow-version-change` to accept that. `run_settings.txt` lists the version used
  each time.
- **The folder has no record of a run**: it was made by a GRACy from before `--resume`, or isn't a run's.

If you deleted a result that a remaining stage needs, the stage that makes it runs again. GRACy doesn't notice
other deleted results.
