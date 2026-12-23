# 10. Troubleshooting and known limitations

This chapter helps you find your way when something goes wrong. Each problem is explained in the chapter
of the module it belongs to, so this one mostly says where to look.

## When a sample fails

A failed sample doesn't stop the others. [Chapter 3](03-launching-and-the-gui.md#finding-out-why-a-sample-failed)
says which files to read. In short, look at them in this order:

1. **The batch summary**, which the window shows at the end and saves as `batch_summary.txt`. It gives one
   line for each failed sample.
2. **The `FAILED` file** that the line names. It says which stage failed, and with which tool. If a tool
   failed, it gives the command and the last lines that the tool printed.
3. **The log** (`logFile.log`, or `…_logFile.txt`), to see what happened before.
4. **`tools.log`**, with every command and everything it printed, if you need all of it.

### Reading the summary's line

Each failed sample's line has the same parts:

```
trunc: FastqError: trunc_2.fastq: record 100 is incomplete (file ends before its quality line) in stage input check (see /home/ana/hcmv/genotypes/trunc_1_FAILED)
```

That is the sample, the reason, the stage, and the `FAILED` file. The reason is one of three kinds:

| The reason looks like | What it means | What to do |
|:---|:---|:---|
| `bowtie2 exited 1` | A tool stopped with an error. | Read the end of the `FAILED` file, which shows what the tool said. |
| `fastuniq not installed` | A tool is missing from GRACy's folder, so the installation isn't complete. | Run `bash install.sh` again ([chapter 2](02-installing.md#install)). |
| `FastqError: …`, `ValueError: …` | One of GRACy's own checks found a problem, and says what it is. | See [Common failures](#common-failures) below, and the module's chapter. |

If instead a message says that a module **stopped unexpectedly**, the fault is in GRACy, not in your data.
Please [report it](03-launching-and-the-gui.md#finding-out-why-a-sample-failed).

### Running it again

Fix the cause, and run only the failed samples again. Their old `FAILED` files are removed when they start.
Where you can run them depends on the module:

- **Reads filtering** can run them in the same folder ([chapter 4](04-reads-filtering.md#choosing-the-output-folder)).
- **Genotyping, assembly, annotation and SNP calling** replace the old results of the same sample.
- **ENA submission** needs a new, empty folder, and mustn't register anything twice
  ([chapter 9](09-ena-submission.md#when-a-sample-fails)).
- **`run_pipeline.py`** runs them again with `--resume` ([chapter 11](11-running-the-whole-pipeline.md#resuming-a-run)).

For an assembly that fails in a late stage, choose **Leave intermediate files** = Yes when you run it again.
The [sample folder](06-de-novo-assembly.md#the-sample-folder) then keeps what each stage made, so that you
can see where it went wrong.

## Common failures

### Before anything runs

These come up in a message as soon as you press **Run**, and nothing is run.

| Message | Where it is explained |
|:---|:---|
| **Some of the selected files couldn't be paired** | [Chapter 3](03-launching-and-the-gui.md#how-read-files-are-paired): how the two files of a sample must be named. |
| `The output folder's path contains a space …` | [Chapter 3](03-launching-and-the-gui.md#naming-output-folders-and-samples): which folder names always work. |
| **Some reads files would be overwritten** | [Chapter 4](04-reads-filtering.md#choosing-the-output-folder): use a new, empty folder. |
| **This folder already holds an ENA submission's records.** | [Chapter 9](09-ena-submission.md#the-output-folder). |
| `run_pipeline.py` refuses to resume | [Chapter 11](11-running-the-whole-pipeline.md#when-it-refuses). |

A message that a table, a file or a folder must be chosen means just that.

### The input check

Reads filtering, genotyping, assembly and SNP calling check every read file before they use it. A damaged
file fails its sample in the stage **input check**. These are the messages, from a run with damaged copies
of the test reads:

| Message | What it means |
|:---|:---|
| `gz_1.fastq: compressed input is not supported; decompress first` | The file is gzipped, though its name doesn't say so. Decompress it with `gunzip`. |
| `trunc_2.fastq: record 100 is incomplete (file ends before its quality line)` | The file was cut short, usually by a copy or download that didn't finish. Fetch it again. |
| `cut_1.fastq: record 101 is incomplete (file ends after its header)` | The same. |
| `empty_1.fastq: holds no reads` | The file is empty. |
| `uneven_1.fastq has 100 records but uneven_2.fastq has 99` | The two files of a pair must have the same number of reads. One of them is probably cut short. |

A file that isn't FASTQ at all fails with a message that a record doesn't start with `@`, or has no `+`. A
read whose quality line is a different length from its sequence is reported with both lengths.

Only ENA submission takes gzipped reads, and it doesn't check them this way: ENA checks them itself.

### In a module

| Module | Failure | Where it is explained |
|:---|:---|:---|
| Assembly | `SPAdes ran out of memory` | [Chapter 6](06-de-novo-assembly.md#if-a-sample-fails), and [Threads and memory](06-de-novo-assembly.md#threads-and-memory). |
| Assembly | `ScaffoldTooShort: only 41,697 bases of the scaffold come from the sample's contigs …` | Too little of the genome assembled to build on: [chapter 6](06-de-novo-assembly.md#too-little-of-the-genome-assembled). |
| Assembly | `ScaffoldTooShort: none of the sample's contigs could be placed on the reference …` | The same, with nothing placed at all: [chapter 6](06-de-novo-assembly.md#too-little-of-the-genome-assembled). |
| Assembly | `ScaffoldTooShort: the sample's contigs hold only 1,861 known bases …` | The same, with too little assembled for the scaffolding step to finish: [chapter 6](06-de-novo-assembly.md#too-little-of-the-genome-assembled). |
| Assembly | Stage 2 or 3 fails for another reason | Often too few HCMV reads: [chapter 6](06-de-novo-assembly.md#if-a-sample-fails). |
| Annotation | `annotation takes one genome sequence per file` | [Chapter 7](07-annotation.md#inputs-and-settings). |
| SNP calling | `the annotation and coding sequences don't belong to this reference genome` | [Chapter 8](08-snp-calling.md#the-three-reference-files). |
| ENA submission | Any | [Chapter 9](09-ena-submission.md#when-a-sample-fails), and [When nothing is submitted](09-ena-submission.md#when-nothing-is-submitted). |

### Installing

| Problem | Where it is explained |
|:---|:---|
| The install ends with `GRACy's installation is INCOMPLETE` | [Chapter 2](02-installing.md#install): run `bash install.sh` again, and read the lines above the list, or `src/installation.log`, if the same part fails twice. |
| The install says `The disk or your quota is full` | [Chapter 2](02-installing.md#install): free some space or ask for a bigger quota (`df` doesn't show a quota), then run `bash install.sh` again. |
| The install says `conda couldn't download GRACy's packages` | [Chapter 2](02-installing.md#install): check the network and any proxy settings, then run `bash install.sh` again. |
| The install says `Not enough free space` | [Chapter 2](02-installing.md#what-you-need): a fresh install needs about 9 GB free. Nothing was installed. |
| The installer refuses GRACy's folder | [Chapter 2](02-installing.md#choose-the-folder-first): its path can't have a space, or `"` `'` `\` `$` `` ` ``. |
| GRACy stopped working after its folder was moved or renamed | [Chapter 2](02-installing.md#choose-the-folder-first): install it again. |
| A tool doesn't start | [Chapter 2](02-installing.md#check-the-tools-run): `verify_toolchain.sh` checks every tool. |
| A note about your conda configuration | [Chapter 2](02-installing.md#a-note-about-your-conda-settings): it concerns other software, not GRACy. |
| The windows are too small or too large | [Chapter 3](03-launching-and-the-gui.md#if-the-windows-are-too-small-or-too-large). |

### Memory

Assembly needs the most memory: at least 5 GB, counting RAM and swap together ([chapter
2](02-installing.md#what-you-need)). Its **Memory limit (GB)** setting is explained in [chapter
6](06-de-novo-assembly.md#threads-and-memory). Removing human reads in reads filtering takes about 3.5 GB
([chapter 4](04-reads-filtering.md#host-reference-bowtie2-index)). Genotyping and SNP calling need about 1 GB
for each sample ([chapter 5](05-genotyping.md#settings), [chapter 8](08-snp-calling.md#settings)). Under WSL2,
raise `memory=` and `swap=` in `.wslconfig`.

## Warnings

A sample that **completed with warnings** has its results, but GRACy found something you should look at.
Each module's chapter explains its own:

| Module | Its warnings, such as | Where they are explained |
|:---|:---|:---|
| Reads filtering | `no reads match HCMV (Merlin)` | [Chapter 4](04-reads-filtering.md#a-sample-with-no-hcmv-reads) |
| Genotyping | `low coverage`, `no call in 4 of 13 genes`, `likely mixed infection` | [Chapter 5](05-genotyping.md#warnings) |
| Assembly | `1 gap left open`, `5' missing end`, `3' overlong end`, `possible mixed infection`, `SPAdes runs failed` | [Chapter 6](06-de-novo-assembly.md#warnings) |
| Annotation | `pseudogenes`, `incomplete genes`, `loci missing`, `RNAs not annotated` | [Chapter 7](07-annotation.md#what-the-batch-summary-says) |
| SNP calling | `2 genes differ from the coding sequences file` | [Chapter 8](08-snp-calling.md#the-three-reference-files) |
| SNP calling | `low coverage`, `no reads match the reference` | [Chapter 8](08-snp-calling.md#how-much-coverage-you-need) |
| `run_pipeline.py` | stages `skipped (no reads match HCMV)` | [Chapter 11](11-running-the-whole-pipeline.md) |

Annotation's warnings are about the genes, not the run. Every strain we tried had at least one ([chapter
7](07-annotation.md#what-the-batch-summary-says)).

### Results that look fine but may not be

Some problems give **no warning**. Check for these yourself:

- **A sample with only a few HCMV reads** gets no warning from reads filtering. Check its coverage in the
  [summary table](04-reads-filtering.md#a-sample-with-no-hcmv-reads).
- **Results from an older GRACy**: some SNP effects were wrong ([chapter
  8](08-snp-calling.md#results-from-older-versions-of-gracy)).

## Known limitations

**Computers**

- **Linux only,** on 64-bit Intel or AMD processors. There is no macOS or native Windows version. On
  Windows, GRACy runs under WSL2 ([chapter 2](02-installing.md#what-you-need)).
- **GRACy's folder** can't be moved after the install, and its path can't have a space in it ([chapter
  2](02-installing.md#choose-the-folder-first)).
- **Some output folders are refused.** Assembly, annotation and `run_pipeline.py` can't work in a folder
  whose path has a space or certain other characters in it. They tell you before anything runs. [Chapter
  3](03-launching-and-the-gui.md#naming-output-folders-and-samples) says which names always work. Input
  files can be anywhere.
- **Accented letters in paths need a UTF-8 locale.** Assembly, SNP calling and ENA submission use Java
  tools, which read a path with a letter such as `é` in it only in a UTF-8 locale. GRACy finds one on the
  computer itself. A computer with none can't use such paths in those modules, and each sample's `tools.log`
  says so.

**Running batches**

- **There is no Cancel button.** Ctrl-C in the terminal stops every module at once ([chapter
  3](03-launching-and-the-gui.md#stopping-a-batch)).
- **Stopping an ENA submission doesn't take back** what was already sent ([chapter
  9](09-ena-submission.md#stopping-a-batch)).

**Results**

- **The repeats.** Parts of the HCMV genome occur twice. If the two copies differ in a sample, the genome
  may mix them ([chapter 6](06-de-novo-assembly.md#the-repeats)), and SNP calling reports apparent mixtures
  there ([chapter 8](08-snp-calling.md#snps-in-the-repeats)).
- **Gaps** that too few reads cover can be left open in a genome ([chapter
  6](06-de-novo-assembly.md#gaps-left-open)).
- **SNP calling finds single-base changes only,** not inserted or deleted bases ([chapter
  8](08-snp-calling.md#what-it-does)).
- **Rare variants are missed.** Below a frequency of about 10%, SNP calling misses most of them ([chapter
  8](08-snp-calling.md#rare-variants)), and genotyping can miss a second strain at low coverage ([chapter
  5](05-genotyping.md#inputs)).
- **Each SNP's effect is judged on its own,** so two SNPs in one codon can show the wrong amino acid
  ([chapter 8](08-snp-calling.md#what-the-effects-mean)).
- **Annotation takes one sequence per file,** so an assembly in pieces must be joined or split first
  ([chapter 7](07-annotation.md#inputs-and-settings)).
- **ENA submission sends reads only,** not genomes or annotations ([chapter 9](09-ena-submission.md)).
