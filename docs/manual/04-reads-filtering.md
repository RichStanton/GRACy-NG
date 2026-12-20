# 4. Reads filtering

## What it does

Reads filtering prepares your raw sequencing reads for the other modules. It can:

- remove reads that come from the host (human) genome
- trim sequencing adapters and low-quality bases
- remove duplicate read pairs
- show how much of the HCMV genome your reads cover, and how evenly
- give the samples new names.

You choose which of these to do. Most people run it first and use its output for genotyping and
assembly. It is also a quick way to see whether a sample holds enough virus to be worth assembling.

## How it works

Each sample goes through the steps you ticked, always in this order:

1. **Input check.** GRACy reads both files to the end, to catch damaged or incomplete ones. This always
   runs.
2. **Merlin alignment of the original reads.** The reads are aligned to the HCMV reference strain,
   Merlin, as a picture of the sample before filtering.
3. **Host removal.** The reads are aligned to the host genome with Bowtie 2. A pair is kept only if
   *neither* of its reads matches the host.
4. **Trimming.** Trim Galore removes the adapter sequence and the low-quality bases (below Phred 20) at
   the end of each read. If either read of a pair ends up shorter than 20 bases, the pair is dropped.
   On a sample from a two-colour sequencer it also removes [poly-G tails](#poly-g-trimming).
5. **Deduplication.** FastUniq compares the sequences of both reads. Where several pairs are identical,
   which usually means PCR copies of one DNA fragment, it keeps one.
6. **Merlin alignment of the filtered reads**, and then of the deduplicated reads, to show what
   filtering changed.

Your original files are only read, never changed.

## Walkthrough

This uses the two samples in GRACy's `testDataset/reads` folder, `merlin` and `merlinVar`. Each has
100,000 read pairs. It takes about a minute.

1. Make a new, empty folder for the results, such as `/home/ana/hcmv/filtered`.
2. In the launcher, click **Read filtering**.
3. Press **Select files**, go to `testDataset/reads` in your GRACy folder and select all four files. The
   two samples appear in the list.
4. Under **Output folder**, press **Open folder** and choose the folder you made.
5. Set **Number of threads** to 4.
6. Tick **Adapters trimming**, **Reads deduplication** and **Merlin reference alignment**.

The window now looks like this:

![The reads filtering window, ready to run the walkthrough](img/readsfiltering-window.png)

7. Press **Run**.

When the message says **2 of 2 samples completed**, open `summaryTable.txt` in the output folder. A
spreadsheet program shows it best. Its main rows are:

| Statistics | merlinVar | merlin |
|:---|:---|:---|
| Original reads | 200000.0 | 200000.0 |
| Number Reads after adaptor trimming | 200000.0 | 200000.0 |
| Number Reads after deduplication | 199964.0 | 199976.0 |
| Percentage Reads after deduplication | 99.98 | 99.99 |
| Merlin coverage for original reads | 126.96 | 126.984 |
| Percentage Original reads mapping to Merlin | 99.91 | 100.00 |
| Merlin coverage for deduplicated reads | 126.592 | 126.631 |
| Percentage of bases covered by deduplicated reads | 100.00 | 100.00 |

These are very clean samples, so filtering hardly changes them: no pair is lost to trimming, and only 18
and 12 pairs are duplicates. Nearly every read is HCMV, and each base of the genome is read about 127
times. [Reading the results](#reading-the-results) says what to expect of real samples.

## Inputs

### The reads

Reads filtering takes paired reads in uncompressed `.fastq` or `.fq` files. [Chapter
3](03-launching-and-the-gui.md#how-read-files-are-paired) explains how the two files of a sample must be
named.

If your files end in `.gz`, decompress them first. For example, `gunzip -k sample_1.fastq.gz` makes
`sample_1.fastq` and keeps the original. The file chooser doesn't list `.gz` files, and a compressed
file that has merely been renamed fails the input check.

The input check also fails a sample if a read record is incomplete, if a read and its quality line have
different lengths, if a file holds no reads, or if the two files hold different numbers of reads. The
usual cause is a download or copy that was cut short, so fetch the file again.

### Choosing the output folder

**Use a new, empty folder for each batch.**

GRACy never replaces a reads file. If it would have to, it shows the warning **Some reads files would be
overwritten** and runs nothing. Press **Show Details** to see which files. This happens when:

- a reads file with the name of a new result is already in the output folder. It may be your original
  reads, if you chose their own folder, or the results of an earlier run.
- two of the samples you selected would give a file with the same name. For example, with deduplication
  alone, `s` and an earlier run's `s_dd` both give `s_dd_1.fastq`. Select only one of them.

So to run a batch again, choose another folder, or delete its old reads first. If only some samples
failed, you can run those again in the same folder, because a failed sample leaves no reads there.

The other results aren't protected: logs, plots, `summaryTable.txt` and `batch_summary.txt` are replaced
by a new batch in the same folder, and the two summaries cover only the latest batch.

## Settings

Every task is unticked when the window opens. Tick the ones you want.

| Setting | What it does |
|:---|:---|
| **Output folder** | Where the results go. See [above](#choosing-the-output-folder). |
| **Number of threads** | How many processor cores the alignments use, from 1 to 24. The other steps don't get faster with more. |
| **Host reads removal** | Removes host reads. Needs the **Host reference bowtie2 index**. |
| **Adapters trimming** | Trims adapters and low-quality ends. **Adapter 1** and **Adapter 2** are optional. |
| **Poly-G trimming** | With **Adapters trimming**: Auto (the default) decides for each sample whether to trim [poly-G tails](#poly-g-trimming); On or Off for every sample. |
| **Sample file name recoding** | Gives the samples new names. Needs the **Recoding file**. |
| **Reads deduplication** | Removes duplicate pairs. |
| **Merlin reference alignment** | Adds a [coverage plot](#the-coverage-plot) and the Merlin rows of the summary table. The reads themselves are the same with or without it. |

As a starting point for clinical samples, tick everything except recoding. Host removal
matters most if you will share the reads, because human reads from a patient are personal data.

### Host reference bowtie2 index

This is the host genome in the form Bowtie 2 searches. GRACy doesn't include one, because of its size.
To get the human one:

1. On the [Bowtie 2 index page](https://benlangmead.github.io/aws-indexes/bowtie), download **GRCh38
   no-alt analysis set**. It is a 3.7 GB zip file.
2. Unzip it into a folder you will keep. It holds six files ending in `.bt2`, about 4 GB in all, and
   GRACy needs all six.
3. In GRACy, press **Open file** under **Host reference bowtie2 index** and choose the file ending in
   `.rev.1.bt2`, here `GRCh38_noalt_as.rev.1.bt2`. It is the only one the file chooser lists.

Removing human reads with this index takes about 3.5 GB of memory. We tried it on a mixture of 60,000
human and 20,000 HCMV reads made by computer: it removed every human read and lost 4 of the HCMV reads.
This index also contains the Epstein-Barr virus genome, so reads from that virus are removed as well.

For another host, make an index from its genome with Bowtie 2's `bowtie2-build`.

### Adapter 1 and Adapter 2

Leave both blank, and Trim Galore works out which adapter was used. It recognises the Illumina
universal, Nextera and small RNA adapters, and uses the Illumina one if it finds none of them.

If your library used something else, give **both**: the sequence to trim from read 1 and the one to trim
from read 2, using only the letters A, C, G and T. If they are the same, enter it twice.

Each needs at least 6 bases, because a shorter one also matches real sequence by chance: in a test on
reads with no adapter, one of 5 bases removed 7% of the sequence. If you fill in only one, or either is
too short, GRACy says so and runs nothing. With **Adapters trimming** unticked, both boxes are ignored.

To see which adapter was used, search `<sample>_tools.log` for `Adapter:`.

### Poly-G trimming

A two-colour sequencer (NextSeq, NovaSeq, MiSeq i100) records a base it saw no signal for as a G. A read
that runs past the end of its piece of DNA therefore ends in a run of Gs that isn't in the virus: a
**poly-G tail**. A four-colour sequencer (MiSeq) can't produce one, and a run of Gs in its reads is real
sequence. Trimming the tails off a two-colour sample's reads makes its genome more accurate. Trimming a
four-colour sample's real G runs damages it.

With **Auto**, GRACy decides for each sample:

1. It reads the instrument from the first read name. A MiSeq (a name like `M00123`) is four-colour: no
   trimming. A NextSeq (`NB…`, `VH…`) or a MiSeq i100 (`SH…`) is two-colour: the tails are trimmed.
2. Any other name, including reads renamed by a public archive, goes to a count: the share of the first
   million reads that end in a poly-G tail (at least 10 bases, at least 90% G). At 0.1% or more the tails
   are trimmed. Four-colour samples we measured stayed under 0.04%; two-colour ones were at 0.28% or more.

**On** and **Off** skip the decision and apply to every sample. Use them if you know better than the
reads, for example for reads that were trimmed already and renamed, which can count under 0.1% even
from a two-colour machine.

Each sample's log says what was decided and why, for example:

```
Poly-G trimming on: two-colour sample (instrument VH00123)
Poly-G trimming off: four-colour sample: instrument SRR1234567.1 not known, and 0.012% of the first 1,000,000 reads end in a poly-G tail (under 0.1%)
```

SNP calling always cuts the tails itself, whatever this setting
([chapter 8](08-snp-calling.md#poly-g-tails)).

### Recoding file

Sequencing centres often name files by their own codes. Recoding names the *output* files after your
samples instead, and leaves the original files alone.

The recoding file is plain text with two columns, separated by a **tab**: the name of the read 1 file,
and the new name for it. For example:

```
A7731_S12_R1_001.fastq	patient01_1.fastq
A7732_S13_R1_001.fastq	patient02_1.fastq
```

Here the first sample's results are named `patient01`. Some rules:

- List only read 1 files. Read 2 follows.
- The new name must also be that of a read 1 file. It must end in `_1.fastq` or `_R1_001.fastq` (or the
  same with `.fq`).
- Every sample you select must be in the table, and no two may get the same new name.
- The table can list samples you haven't selected, so one file can serve a whole project.

In a spreadsheet program, save it as *tab-delimited text*. GRACy checks the table before it runs
anything, and names any line that is wrong.

## Outputs

All results go straight into the output folder. The ending of each name shows what was done to the
reads: `_nh` is host reads removed (*no host*), `_tr` is trimmed and `_dd` is deduplicated. With every
task ticked, a sample called `merlin` gives:

| File | What it is |
|:---|:---|
| `merlin_nh_tr_1.fastq`, `merlin_nh_tr_2.fastq` | The filtered reads, *before* deduplication. |
| `merlin_nh_tr_dd_1.fastq`, `merlin_nh_tr_dd_2.fastq` | The filtered reads, deduplicated. |
| `merlin_nh_tr_dd_covPlot` | Coverage plot of the deduplicated reads. |
| `merlin_logFile.txt`, `merlin_tools.log` | The log, and every command run with what it printed. |
| `summaryTable.txt` | The numbers for every sample of the batch that completed. |
| `batch_summary.txt` | How each sample ended. |

The plot comes as `.png`, `.pdf`, `.eps` and `.svg`. The endings of steps you didn't tick are left out:
the walkthrough had no host removal, so its files are called `merlin_tr_1.fastq` and so on.

A failed sample leaves a file such as `merlin_FAILED`, which says why ([chapter
3](03-launching-and-the-gui.md#finding-out-why-a-sample-failed)).

### Which reads to use next

| Module | Reads to use |
|:---|:---|
| [Genotyping](05-genotyping.md) | Before deduplication (without `_dd`). The module removes duplicates itself. |
| [De novo assembly](06-de-novo-assembly.md) | Deduplicated (`_dd`) to assemble, and those before deduplication to fill the gaps. |
| [SNP calling](08-snp-calling.md) | Before deduplication. The module can remove duplicates itself. |

## Reading the results

### The summary table

`summaryTable.txt` is tab-separated, with a column for each sample. It has only the rows for the tasks
you ticked.

| Row | What it tells you |
|:---|:---|
| **Original reads** | The reads you started with, counting both files: 100,000 pairs are 200,000 reads. |
| **Number** and **Percentage Reads after** *a step* | The reads left after that step. The percentage is always of the *original* reads. |
| **Merlin coverage** | The average number of reads over each base, counting **only the bases that have any**. |
| **Number** and **Percentage … mapping to Merlin** | How many reads match HCMV. The percentage is of the reads that were aligned in that step, not of the original ones. |
| **Number** and **Percentage of bases covered** | How much of Merlin's 235,646 bases has at least one read. |

The Merlin rows appear up to three times: for the original reads, for the filtered reads (their name
says which steps were run, such as "reads after host reads removal and adaptor trimming"), and for the
deduplicated reads.

What to look for:

- **Many reads lost to host removal** means that much of what was sequenced was human. This is common in
  clinical samples. What matters is how many reads are left, and how well they cover the genome.
- **Many reads lost to deduplication** suggests there was little virus to start from, so PCR copied the
  same fragments many times. The coverage of the deduplicated reads is then the truer measure of your
  data.
- **Few reads mapping to Merlin after host removal** means that something other than human or HCMV is
  there, such as bacteria or another virus.
- **Read the coverage and the bases covered together.** A sample with a few small patches of the genome
  can show a high coverage, because bases with no reads aren't counted in that average.

### The coverage plot

![Coverage of Merlin by the deduplicated reads of the merlin sample](img/readsfiltering-coverage.png)

Each sample gets one plot, of its **most-filtered reads**: the deduplicated reads if you ticked
deduplication, otherwise the reads after host removal and trimming, otherwise the reads as given. Its name
says which, as the read files' names do. The deduplicated reads are plotted, and not those before
deduplication, because a duplicate pair is a copy of one piece of DNA: it adds depth but no evidence.
Genotyping and SNP calling remove duplicates themselves, so this is close to the coverage they work from.
The summary table still has the Merlin rows of every set of reads.

The plot runs along the Merlin genome from left to right. Its height is the average number of reads over
each stretch of 200 bases. Check where the vertical axis starts, because it is often not at 0.

This plot, from the walkthrough, is what even coverage looks like: it varies around 127 all the way
along and falls only at the two ends, where fewer reads can overlap. In your own samples:

- **A narrow dip to near 0** is often real variation and not missing data. Some HCMV genes, such as
  *RL12*, *UL73* and *UL146*, differ so much between strains that reads from your strain may not match
  Merlin's version. A wide gap can be a true deletion.
- **Large blocks at very different heights** suggest that the sample was amplified unevenly, for example
  with overlapping PCR products.
- **A few isolated peaks with nothing between them** mean there is too little virus to assemble a
  genome.

### A sample with no HCMV reads

A negative control, or a sample with no virus, completes **with a warning**. You still get its filtered
reads and its column in the summary table.

| Warning | What it means |
|:---|:---|
| **no reads match HCMV (Merlin)** | None of the original reads match. The Merlin rows of the summary table are 0, and there is no coverage plot. |
| **no reads after host reads removal match HCMV (Merlin)** | Some original reads matched, but filtering removed them all. The Merlin rows of the original reads show how many there were. There is no coverage plot. |
| **no reads left after host reads removal** | That step removed every read. The steps after it are skipped, their rows are 0 and the read files are empty. **After adaptor trimming** means the same for trimming. |

Only the last kind is given without **Merlin reference alignment**, because the others need that task.

There is no warning for a sample with just a few HCMV reads, so check the coverage and the bases covered
in the summary table. A handful of reads in a negative control can come from another sample.
