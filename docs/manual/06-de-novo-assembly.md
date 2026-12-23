# 6. De novo assembly

## What it does

Assembly builds a sample's complete HCMV genome from its reads. The result is one sequence, the
**genome**, with a list of any places you should check.

*De novo* means that the reads are first joined to each other, without a reference. A known strain,
Merlin, is used only afterwards, to put the pieces in order. This way, the genome keeps the sample's own
version of the genes that differ between strains.

## How it works

Each sample goes through six stages:

1. **Clean reads.** Low-quality ends are trimmed, and poor or short reads are dropped.
2. **De novo assembly.** SPAdes joins the reads into long pieces, called **contigs**. GRACy does this
   ten times, with 10% to 90% of the reads, because more reads don't always assemble better. It keeps
   the best. (SPAdes writes them to a file called `scaffolds.fasta`, but they are contigs: nothing has
   put them in order yet.)
3. **Scaffolding.** The contigs are put in order and orientation along the Merlin reference, which makes
   the **scaffold**. Where two contigs don't meet, GRACy looks for a published HCMV genome that your
   reads match there, and uses its sequence *only at positions your own reads cover*. All other unknown
   bases are written as `N`. A sample whose contigs supply fewer than 150,000 bases of the scaffold
   [fails here](#too-little-of-the-genome-assembled): there is not enough of the genome to build on.
4. **First consensus.** The reads are aligned to the scaffold, and a base is changed where at least 2 reads
   show another base and more reads show it than the current one. An insertion or deletion needs at least
   8 reads. This replaces anything borrowed in stage 3 that differs from your sample.
5. **Refine assembly.** GRACy looks for **gaps**, which are stretches that fewer than 3 reads cover. It
   tries to close each one by building across it with the **fill reads** (below).
6. **Final consensus.** The two ends of the genome are rebuilt, and the consensus is made again. The
   genome is delivered, and its ends are compared with Merlin's.

Each sample has two sets of reads:

- The **assembly reads** are used in every stage. Deduplicated reads are best.
- The **fill reads** are used only to close gaps and, if needed, to rebuild the ends. Use the reads
  *before* deduplication. They can be the same files as the assembly reads.

For code-level detail, see [ARCHITECTURE.md](../../operations/architecture/ARCHITECTURE.md).

## Before you start

- **Memory:** the test samples and a large clinical sample (1.4 million pairs of 300-base reads) each needed
  just over 4 GB, counting RAM and swap together.
- **Time:** the two test samples take 11 minutes together with 8 threads. Real samples can take much
  longer, and each gap adds a few minutes.
- **Names:** your reads can be in any folder. The output folder and the samples need [plain
  names](03-launching-and-the-gui.md#naming-output-folders-and-samples), without spaces. GRACy names each
  sample after its read files, so you may have to rename those.
- **Coverage:** aim for at least 40-fold. [Below](#how-much-coverage-is-enough) is what happens with
  less.

## Walkthrough

This assembles the reads you filtered in [chapter 4's walkthrough](04-reads-filtering.md#walkthrough),
in `/home/ana/hcmv/filtered`.

1. In the launcher, click **Assembly**.
2. Press **Create samples from reads…**. A new window opens.
3. Press **Select assembly reads…** and select the four files whose names contain `_tr_dd_`.
4. Next to **Output folder**, press **Choose…** and pick a new, empty folder, such as
   `/home/ana/hcmv/assembly`.

The window now looks like this:

![The window that creates the samples, filled in for the walkthrough](img/assembly-create-samples.png)

You haven't chosen any fill reads. GRACy found the files without `_dd` in the same folder, and uses
those.

5. Press **Create**. GRACy writes a settings file, or **conf**, for each sample, and lists them in the
   assembly window.
6. Set **Number of threads** to 8 (or the number of cores your computer has, if fewer). Leave
   **Memory limit (GB)** at 8.

![The assembly window, ready to run the walkthrough](img/assembly-window.png)

7. Press **Run**, and wait for the message **2 of 2 samples completed**.

The output folder now has the two genomes, `merlin_genome.fasta` and `merlinVar_genome.fasta`. Both are
235,645 bases long with no `N`, and neither sample has a warning.

As the reads of `merlin` come from the Merlin reference, its genome should be the same as the reference.
It is: every one of its bases matches, and only the very first base of the reference is missing. The
genome of `merlinVar` differs from Merlin at about 4,000 positions, as it should.

## Inputs

Assembly reads one **conf** for each sample: a small text file, ending in `.conf`, with the sample's
name, its reads and its settings. The easiest way to make them is from your read files. You can also
[write them yourself](#the-conf-file).

The reads must be uncompressed `.fastq` or `.fq` files.

### Creating the samples from read files

**Create samples from reads…** makes a conf for each pair of reads:

| Field | What to choose |
|:---|:---|
| **Assembly reads** | Both files of every sample. After a full reads filtering run, select the files ending in `_nh_tr_dd_1.fastq` and `_nh_tr_dd_2.fastq`. |
| **Fill reads (optional)** | Leave this empty if you used GRACy's reads filtering: the same reads without `_dd` are found for you. If there are none, the assembly reads are used. |
| **No fill reads** | Tick this to skip closing gaps. It turns stage 5 off, so gaps are neither closed *nor reported*. |
| **Template conf** | The conf whose settings every sample gets. The one filled in suits most samples. |
| **Output folder** | Where the confs go. It becomes the **batch folder**, and the results go there too. |

Each sample is named after its files, without the endings that reads filtering adds:
`S12_nh_tr_dd_1.fastq` becomes `S12`.

If you select fill reads yourself, they are matched by name. `S12` matches `S12_nh_tr`, and `sample134`
matches `sample134_original`. If several match, the one sharing the longest name is used.

The table shows what will be made. Check the **Fill reads** column before you go on. Anything wrong is
listed under **Problems**, and **Create** is greyed out until there are none. Two notes:

- GRACy never replaces a conf that is already in the output folder. To start afresh, choose another
  folder, or delete the old conf.
- **already has output** means that the sample was run there before. Its results will be replaced.

#### From the command line

`make_confs.py` does the same without a window, for use on a cluster or in scripts. Run it from the
GRACy folder:

```bash
src/condaApp/bin/python \
    src/scripts/assembly/make_confs.py --reads filtered/*_tr_dd_[12].fastq \
    --out assembly/
```

It lists the samples and the confs it wrote. If there is any problem, it writes nothing and ends with
exit code 1, for scripts to check. The options are `--fill` (fill reads), `--no-fill`, and `--template`
(a conf to copy the settings from).

To run the assembly itself without a window, see [chapter 11](11-running-the-whole-pipeline.md).

### The conf file

This is the conf that the walkthrough makes for `merlin`:

```
Project_name	merlin
Read1_toAssemble	/home/ana/hcmv/filtered/merlin_tr_dd_1.fastq
Read2_toAssemble	/home/ana/hcmv/filtered/merlin_tr_dd_2.fastq
Read1_toFill	/home/ana/hcmv/filtered/merlin_tr_1.fastq
Read2_toFill	/home/ana/hcmv/filtered/merlin_tr_2.fastq
#Perform reads quality filtering
Reads_quality_filter	yes
minQualMean	28
trimLeft	7
trimQualRight	28
trimQualWindow	30
trimQualStep	5
minLen	50
#Perform denovo assembly
Denovo_assembly	yes
#Perform Scaffolding
Scaffolding	yes
#Perform first consensus call
First_Consensus_call	yes
#Refine assembly
Refine_assembly	yes
#Create second consensus
Second_consensus_call	yes
```

Each line is a name and a value, separated by a tab or spaces. The order doesn't matter, and lines
starting with `#` are comments. If you write your own, start from a copy of `data/assembly.conf` in the
GRACy folder.

**The sample**

| Setting | What it is |
|:---|:---|
| `Project_name` | The sample's name: letters without accents, digits, `.`, `_` and `-`. It names the sample's folder and results, so each sample in a batch needs its own. A name with a space or a character such as `&` or `(` in it is refused. |
| `Read1_toAssemble`, `Read2_toAssemble` | The assembly reads. |
| `Read1_toFill`, `Read2_toFill` | The fill reads. You can leave both out if `Refine_assembly` is `no`. |

A path that doesn't start with `/` is taken from the folder the conf is in.

**Stage 1: cleaning the reads**

| Setting | Template | What it does |
|:---|:---|:---|
| `Reads_quality_filter` | yes | Turns the stage on or off. With `no`, the six settings below can be left out. |
| `minQualMean` | 28 | Drops reads whose average quality is below this. |
| `trimLeft` | 7 | Cuts this many bases off the start of every read. |
| `trimQualRight` | 28 | Trims the end of a read for as long as the average quality there is below this. |
| `trimQualWindow` | 30 | How many bases that average is taken over. |
| `trimQualStep` | 5 | How many bases it moves at a time. |
| `minLen` | 50 | Drops reads that are shorter than this after trimming. |

These are whole numbers. All except `minQualMean` can also be `no`, to skip that step.

**Stages 2 to 6**

| Setting | Stage |
|:---|:---|
| `Denovo_assembly` | 2, de novo assembly |
| `Scaffolding` | 3, scaffolding |
| `First_Consensus_call` | 4, first consensus |
| `Refine_assembly` | 5, refine assembly |
| `Second_consensus_call` | 6, final consensus, which delivers the genome |

Each is `yes` or `no`. **For a new sample, leave them all at `yes`.** A stage set to `no` uses the
result of an earlier run of the same sample, and the sample fails if there is none. This lets you repeat
only the last stages, for example with other fill reads. If you run a stage again, also run all the
stages after it.

GRACy checks every conf before it runs anything. If something is wrong, it lists every problem and runs
nothing. For example:

```
merlin.conf line 13: minLen must be a whole number >= 0 or no, not 'fifty'
merlin.conf line 15: unknown key Denovo_asembly (did you mean Denovo_assembly?)
```

## Settings in the window

These apply to the whole batch:

| Setting | Starts as | What it does |
|:---|:---|:---|
| **Configuration files** | (empty) | The samples to run. Fill it with **Create samples from reads…**, or with **Select files** if you have confs already. |
| **Number of threads** | 4, or the number of cores your computer has if fewer | How many processor cores the steps use. More is faster. On a shared computer or a cluster, don't choose more than your job was given. |
| **Memory limit (GB)** | 8 | The most memory that SPAdes may use: 4, 8, 16 or 32. With 4 GB, it uses at most 16 threads. The other steps aren't limited. [See below](#threads-and-memory). |
| **Leave intermediate files** | No | Whether to keep the files that the stages make for their own use. See [below](#the-sample-folder). |

The results go into the folder of the *first* conf in the list.

### Threads and memory

The memory limit is for SPAdes, and for the step before it that evens out very deep coverage, which uses up
to 4 GB. The read aligners, BLAST and jellyfish have no limit, but they used less than that in our runs. With a
limit of 8 GB, the large clinical sample's whole run never used more than 4.1 GB. On a shared computer or a
cluster, ask for a little more memory than the limit you choose.

We assembled `merlin` with 1 thread and 4 GB, 4 threads and 8 GB, and 16 threads and 16 GB, and the large
clinical sample with 4 and 8 GB. Each sample's genome was the same every time. With a low limit, some of
SPAdes' ten runs can run out of memory. GRACy then uses the best of the others, and [warns you](#warnings).

## Outputs

The batch folder gets:

| File | What it is |
|:---|:---|
| `merlin_genome.fasta` | **The genome.** This is the file to use for [annotation](07-annotation.md) and [SNP calling](08-snp-calling.md). |
| `merlin_genome_masked.fasta` | A copy of the genome with every base that fewer than 10 reads cover replaced by `N`. |
| `merlin_lowCoverage.bed` | Where those bases are. Empty if there are none. See [below](#low-coverage). |
| `merlin/` | The sample's own folder. |
| `batch_summary.txt` | How each sample ended, with its warnings. |

Running a sample again replaces these files and the logs in its folder.

### The sample folder

| File | What it is |
|:---|:---|
| `logFile.log` | The log: when each stage ran, and every warning in full. |
| `tools.log` | Every command run, with what it printed. |
| `merlin.conf` | A copy of the conf. |
| `FAILED` | Only if the sample failed: why ([chapter 3](03-launching-and-the-gui.md#finding-out-why-a-sample-failed)). |
| `1_cleanReads/` | The cleaned reads (`qualityFiltered_1.fq` and `_2.fq`), and the ones used for stage 2 (`merlin_hq_1.fastq` and `_2.fastq`). |
| `2_spadesAssembly/` | The contigs (`scaffolds.fasta`, despite the name), and a comparison of the ten assemblies (`assemblyStatistics.txt`). |
| `3_scaffoldsOrientation/` | The scaffold (`finalScaffold.fasta`), and a plot of the distance between read pairs (`insert_size_histogram.pdf`). |
| `4_createConsensus/` | The genome after the first consensus. |
| `5_refineAssembly/` | The genome after closing gaps, and the gaps left open (`notRefined.txt`, empty if there are none). |
| `6_createConsensus/` | The reads aligned to the genome (`dedupped.bam`), and the last corrections made to it (`output_filtered.vcf.gz`). |

Everything else is an **intermediate file**, and is removed when the sample completes. A test sample's
folder takes about 140 MB without them and 1 GB with them. A sample that fails keeps everything, to help
you find out why.

To look at the reads in a genome viewer such as IGV, open `merlin_genome.fasta` and `dedupped.bam`,
**both from `6_createConsensus/`**. The genome in the batch folder has the last corrections added, so
its positions can differ slightly.

In `assemblyStatistics.txt`, each line is one of the ten assemblies. The important columns are the
number of read pairs used (`SubSampledReads`) and the `N50`. Half of the assembly is in pieces at least
as long as the N50, so higher is better. The assembly with the highest N50 is used. For the test samples
it is about 200,000, which is most of the genome in one piece. The last column has no heading: it is the
number of `N` in the assembly.

## Reading the results

### Is the genome good?

Check these, in order:

1. **The batch summary.** Does the sample have warnings? [Below](#warnings) is what each one means.
2. **The length.** Merlin has 235,646 bases. Most strains are within a few thousand of that. A genome
   that is many thousands longer may be [a mixed infection](#mixed-infections).
3. **The number of `N`.** Each `N` is an unknown base. A block of them is a gap that couldn't be filled.

No warnings and no `N` don't prove that every base is right. The coverage matters too.

### How much coverage is enough?

We assembled `merlin` again with fewer and fewer reads, and compared the genomes with the reference. All
four were 235,645 bases long, and none had an `N`:

| Average coverage | Gaps left open | Wrong bases | Bases [listed as low coverage](#low-coverage) | Wrong bases in the list |
|:---|:---|:---|:---|:---|
| 121 | 0 | 0 | 0 | 0 |
| 39 | 0 | 0 | 0 | 0 |
| 19 | 0 | 0 | 740 (0.3%) | 0 |
| 10 | 8 | 2 | 103,828 (44.1%) | 2 |

So a complete-looking genome at low coverage can still have mistakes, and they are where the reads are
thinnest: here both were in the list. That holds less well in real samples. Where a sample's reads disagree
with each other, a base can be wrong even though 10 or more reads cover it, so the list doesn't hold every
wrong base. Treat a sample with this warning as one to check, or to sequence again, and not only at the
listed positions. These are
also ideal reads, spread evenly. In real samples some regions get far fewer reads
than the average, so look at the [coverage plot](04-reads-filtering.md#the-coverage-plot) from reads
filtering as well.

### Warnings

A sample with warnings is complete and has a genome, but you should check it. The batch summary has a
short form of each warning, and the sample's `logFile.log` has the details.

| In the summary | What it means |
|:---|:---|
| **genome 96,523 bp, 40% of Merlin's length** | The genome is less than 90% as long as Merlin (235,646 bp). Published HCMV genomes, lab strains with known deletions among them, are 94% or more, so sequence is missing, at the ends, inside the genome, or both. The missing-end figures beside it can't show all of it, because they reach only 50 kb in from each end. Don't use or submit it as a complete genome. Annotation will report many genes missing. Look at the reads filtering [coverage plot](04-reads-filtering.md#the-coverage-plot) and the gaps left open: the sample may need more reads. |
| **1 gap left open** | A stretch that too few reads cover couldn't be closed. See below. |
| **885 bases (0.4%) covered by fewer than 10 reads** | Those bases rest on little evidence, and some may be wrong. [See below](#low-coverage). |
| **low coverage not checked** | GRACy couldn't count the reads over the finished genome. The log says why, and the masked copy and the list aren't there. |
| **5' missing end, about 2,500 bp** | The genome starts later than Merlin does (or, for **3'**, ends earlier) by more than 1,000 bases, because no reads reached that far. |
| **5' overlong end, about 1,700 bp** | The genome starts before Merlin's start (or, for **3'**, runs on past Merlin's end) by more than 1,000 bases. Published genomes are within about 700 bases of Merlin at either end. Up to 3 kb, it's usually repeat sequence assembled beyond the terminal *a* sequence: the *c* repeat in front of the 5' *a*, or the *b* repeat after the 3' *a*. The virus has that sequence, but inside the genome, not beyond its end. The extra piece is in the genome's length and in every coordinate, the annotation's too. Before you use or submit the genome, align its end to Merlin and cut it back to the terminal *a*. Over 3 kb is more than the repeat can explain. The genome may be arranged differently from Merlin there, so look at it before you trust it. |
| **5' end not checked** | GRACy couldn't measure that end against Merlin. `logFile.log` gives one of three reasons, [below](#an-end-not-checked). Align the genome to Merlin and look at the end yourself. |
| **2.5 kb in the genome twice, including UL9 and UL11: possible mixed infection** | The genome holds a region twice, one copy after the other. No virus does. [See below](#mixed-infections). |
| **duplicated regions not checked** | GRACy couldn't look for regions that are in the genome twice. The log says why. |
| **3 of 10 SPAdes runs failed (out of memory)** | Stage 2 runs SPAdes ten times, on different numbers of reads, and keeps the best result. Some of those runs failed, or ended without assembling anything (`no scaffolds` in the log), which happens when a sample has very few reads. The best of the others was used. `logFile.log` lists them. If they ran out of memory, choose a higher **Memory limit (GB)** and run the sample again. |
| **intermediate files not all removed** | The genome is fine. Some files couldn't be deleted, and `logFile.log` names them. They may be SPAdes' `outputSpades_…` folders in the sample's folder, which stage 2 removes. On a network (NFS) drive that happens when another program still has a file in one open. Delete the folders by hand. |

### An end not checked

To measure an end, GRACy looks for stretches of Merlin near it, first within 10 kb of the end, then up to 50
kb in. A large missing end is measured too. If it still can't measure the end, the log says why:

| In `logFile.log` | What it means |
|:---|:---|
| `about the expected length, but its last 12 kb or so doesn't match the reference` | The end is as long as it should be, but unlike Merlin. The strain may really differ there, or the assembly may be wrong there. |
| `about 3 kb longer than expected, and its last 15 kb or so doesn't match the reference` | The end is longer than Merlin's, and unlike Merlin for more than 10 kb, so GRACy can't tell an [overlong end](#warnings) from a strain that differs there or an assembly that's wrong there. |
| `this part of the genome is arranged differently from the reference` | Near the end, the genome runs the opposite way to Merlin. Some strains have a segment the other way round. |
| `no reference anchor found within 50 kb of the end` | Nothing near the end resembles Merlin. A very large stretch may be missing, or the genome may be very unlike Merlin there. If the genome is also short (the warning above), a large stretch is missing. |

The log says `first` instead of `last` for the 5' end. The size is rough, and includes the repeat at the
end, which is between 1 and 3 kb long.

A line such as `5' end rebuilt from the fill reads` in the log isn't a warning. It tells you which reads
that end came from, in case it looks unusual.

### Gaps left open

We removed all the reads from a stretch of 1,000 bases in the middle of `merlin`. Its log then has:

```
WARNING! 1 gap left open. Positions in merlin_genome.fasta:
119985-121019 (joinScaffolds_careful.py and joinScaffolds.py both failed)
```

Each line has the position of the gap in the delivered genome, and why it is still open:

| Reason | What it means |
|:---|:---|
| `… both failed` | Neither method could build across the gap. Usually there are no reads there, and the log says which way each method ran out: `no read extends past this flank`, or `cap3 assembled no contig`. |
| `within 3 kb of a genome end, not tried` | The methods need sequence on both sides, so gaps this close to an end are only reported. |
| `joined piece …` | A sequence was built, but it was too short or didn't fit on both sides, so it wasn't used. |

GRACy finds each gap in the delivered genome by the sequence on both sides of it. Near an end, stage 6 may
have replaced that sequence, so a position can also read:

- **`about 1901-2900`**: only one side was found. That end of the gap is exact, and the other is worked out
  from the gap's length.
- **`position not found in the delivered genome; 1501-2500 in 5_refineAssembly/finalScaffold.fasta`**:
  neither side was found, or they didn't fit together. The position is the one in the sequence from stage
  5, before the ends were rebuilt.

`5_refineAssembly/notRefined.txt` also lists the gaps, always with their positions in the
`finalScaffold.fasta` beside it. These can be thousands of bases away from those in the delivered genome.

**A gap isn't always a block of `N`.** Where one or two reads cover a base, the genome has the base they
show. In the 10-fold sample above, all 8 gaps have bases and not `N`. The [masked copy](#low-coverage) has
`N` in all 8, but in the three longest only in the parts that fewer than 10 reads cover.

**Blocks of `N` close together are joined first.** Stages 3 and 6 try to fill each block of `N` from the
reads, with a tool called GapFiller. GapFiller mishandles two blocks close together: it can drop the bases
between them, or write some twice, and that can upset the gaps after them too. So two blocks fewer than 50
bases apart are joined into one block of the same length first, and the log says so:

```
N blocks at 230615-230616 and 230619-230629, 2 bases apart, joined into one before gap filling (GapFiller mishandles blocks this close)
```

The few bases between the blocks become `N`, and GapFiller then fills what it can from the reads. The
positions are in the genome as it was at that point, so they can differ a little from the delivered
genome's.

**Check the bases either side of a single `N`.** GapFiller builds into a gap from both sides. Where the two
sides meet, it joins them only if they share at least 10 bases. If they share fewer, it keeps both sides
whole with one `N` between them, so the bases they share are in the genome twice and the genome is a few
bases too long there. In our tests at low coverage, up to 4 gaps in 60 ended like this, each with 3 to 8
bases written twice. A single `N` can also mean the opposite, a gap with a few bases still missing. So
treat the 10 or so bases either side of a single `N` as uncertain, and check them against the reads before
you rely on them, for example where a gene's reading frame crosses it. GRACy doesn't join these sides
itself: a match of fewer than 10 bases is too often chance.

**Gap filling near the ends is checked.** GapFiller also mishandles a gap within a few hundred bases of the
genome's start: in our tests it closed the gap but lost up to about 300 bases after it. So after each
GapFiller run, GRACy checks that the genome's first and last 1,000 bases are all still there, apart from the
10 bases either side of each gap that GapFiller rebuilds. If any are missing, GRACy keeps the genome as it
was before that run, with its gaps, and the log says so:

```
GapFiller's output rejected: bases 126-1000 of the genome it was given aren't in it (a gap 100 bases from the start; GapFiller mishandles gaps this close). The genome before gap filling is kept.
```

The gaps then go on like any other: the next stage tries to close them, or they are reported as left open.
GapFiller's rejected output is kept as `standard_output/standard_output.gapfilled.final.fa.rejected` in the
stage's folder, if you keep intermediate files. The check can't see a loss of only those 10 bases either
side of a gap: in our tests a gap 300 bases from the start lost them.

To close a gap, you need reads that cover it. Try fill reads that were filtered less strictly, or
sequence the sample more deeply. If the gap falls in a gene you are interested in, don't rely on that
gene.

### Low coverage

When the genome is finished, GRACy aligns the reads to it and looks for **low-coverage stretches**, where
fewer than 10 reads cover each base. The genome keeps its bases there, because most of them are right. Two
files beside it show where they are:

- **`merlin_lowCoverage.bed`** lists the stretches, one on each line: the sequence's name, the start, the
  end, and the lowest number of reads in it. It is a BED file, which genome viewers such as IGV can open
  beside the genome. BED counts from 0, so a start of 1000 is base 1,001.
- **`merlin_genome_masked.fasta`** is the same genome with `N` in those stretches. Use it when a wrong base
  would matter more than a missing one, such as when you compare strains base by base. For annotation and SNP
  calling, use the normal genome: the `N` would break genes.

The list and the masked copy show where the evidence is thinnest, not every mistake. A base can be
wrong where 10 or more reads cover it, if they disagree ([How much coverage is
enough?](#how-much-coverage-is-enough)), so it isn't listed, and the masked copy still has it.

Duplicate reads aren't counted. The fill reads are counted too, so a gap that they closed isn't listed. The
first and last few bases aren't listed either, because reads always run out there.

### Mixed infections

If a sample holds two strains, assembly still makes one genome. It can switch between the strains from
one place to the next, or hold both strains' versions of a region one after the other, which makes it
too long. Run [genotyping](05-genotyping.md#is-it-a-mixed-infection) first, and be careful with the
genome of any sample it flags.

GRACy checks the finished genome for a region that is there twice, and warns you if it finds one. It
doesn't change the genome. The log lists each region and each [genotyping
gene](05-genotyping.md) found twice, with the positions of both copies. This is from a test in which we
repeated a stretch of Merlin:

```
WARNING! Regions in the genome twice, in the same direction (possible mixed infection):
Merlin 16,801-19,300: at 16,801-19,300 and at 19,301-21,800 in the genome
UL9: at 16,957-17,480 (G2) and at 19,457-19,980 (G2) in the genome
UL11: at 18,696-19,047 (G1) and at 21,196-21,547 (G1) in the genome
```

The size in the batch summary counts only what is similar enough to Merlin to compare. If just genes are
listed, with no size, their copies were found by their genotypes alone.

If you get this warning:

- **Run genotyping on the same reads**, if you haven't. Second genotypes in several genes confirm a mixed
  infection.
- **Don't submit or compare the genome as it is.** Around the region its order is wrong, and annotation
  takes some genes from one copy and some from the other. Elsewhere it may switch between the strains.

**No warning doesn't prove a single strain.** We assembled mixtures of Merlin and a clinical strain,
PAV11. With 50% or 30% PAV11 the genome had a region twice, and with 15% it didn't. GRACy can also miss a
short region, or one that is unlike Merlin and has none of the genotyping genes. Where the genome only
switches between strains, nothing is there twice, so there is no warning.

### The repeats

Parts of the HCMV genome occur twice: the sequences at its two ends are repeated, reversed, in the
middle. The two copies are normally identical. If they differ in your sample, short reads can't show
which copy they come from, so the genome may mix the two. Don't draw conclusions from small differences
between the copies. In Merlin, the copies are at about positions 1–1,324 and 194,344–195,667, and at
195,089–197,626 and 233,109–235,646.

## If a sample fails

The summary names the stage and the tool. The rest of the batch carries on. Common causes:

- **Stage 2 or 3, and the `FAILED` file says `SPAdes ran out of memory`:** choose a higher **Memory limit
  (GB)**, if your computer has that much, and run the sample again.
- **Input check:** a read file is damaged, cut short or compressed.
- **Stage 3, and the reason mentions the bases of the scaffold:** too little of the genome assembled.
  See below.
- **Stage 2 or 3, for another reason:** often there are too few HCMV reads. Check the summary table from [reads
  filtering](04-reads-filtering.md#the-summary-table).

### Too little of the genome assembled

A sample whose contigs supply fewer than **150,000 bases** of the scaffold fails at stage 3 instead of
delivering a short genome. It has no genome, a `FAILED` file saying why, and its intermediate files are
kept so you can look.

| In the summary | What it means |
|:---|:---|
| **only 41,697 bases of the scaffold come from the sample's contigs (at least 150,000 are needed to build an HCMV genome)** | The contigs that could be placed cover too little of the genome. Anything built on this would be mostly borrowed sequence and `N`. |
| **none of the sample's contigs could be placed on the reference** | No contig was long enough to place at all, so there is no scaffold. `tools.log` has what the scaffolder said. |
| **the sample's contigs hold only 1,861 known bases (at least 150,000 are needed to build an HCMV genome)** | So little assembled that the scaffolding step could not run to the end, so there is no scaffold to measure: the figure is the contigs themselves. `tools.log` has the step's own error. |

The figure counts only the bases your own contigs supplied — not the `N` between them, and not sequence
borrowed from published genomes, which is added after the check. Usually the cause is too little HCMV in
the reads: [reads filtering](04-reads-filtering.md#the-summary-table) reports how much, and
[genotyping](05-genotyping.md#warnings) warns about a thin sample. The answer is normally to sequence
the sample more deeply.

[Chapter 10](10-troubleshooting.md) has more.
