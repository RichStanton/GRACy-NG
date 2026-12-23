# 12. Differences from upstream GRACy

This chapter is for you if you have used [upstream GRACy](https://github.com/salvocamiolo/GRACy) or read
its 2020 manual (v0.1). It lists what you will find different in GRACy-NG, this fork, and links to the chapter that
describes each thing as it is now. The other chapters describe only this fork, without comparing it with
upstream, so this is the one place that does. Changes you wouldn't notice, such as how the code is
organised and tested, aren't listed.

## Results you made with upstream GRACy

Some results from upstream GRACy can be wrong, or less complete than they look. Run the module again on
the same inputs where you rely on them:

| Module | What can be wrong in upstream results |
|:---|:---|
| [Reads filtering](04-reads-filtering.md#the-summary-table) | In `summaryTable.txt`, the rows "for original reads" describe the reads *after* host removal and trimming, and the percentages are cut short rather than rounded (`100.` for 100). |
| [Genotyping](05-genotyping.md#minimum-genotype-share) | About half of the database's k-mers were never counted, so genotypes could be missed, and a genotype could be called on a single k-mer. Small second genotypes were kept or hidden depending on the sample's coverage. |
| [De novo assembly](06-de-novo-assembly.md#is-the-genome-good) | Gaps left open, missing genome ends, poorly covered bases and regions held twice went unreported, so a genome could look complete when it wasn't. The same reads could also give a different genome on each run. |
| [Annotation](07-annotation.md#the-coding-sequences-and-proteins) | RNAs on the minus strand are in the wrong direction. Absent genes could be annotated on weak matches, and some shortened genes were called valid. Stop codons were treated differently. |
| [SNP calling](08-snp-calling.md#results-from-older-versions-of-gracy) | The effects in minus-strand genes with introns are wrong, the last 40 bases of every read were ignored, about half the read pairs didn't count, and the effects file's column names are one out. |

## Installing

[Chapter 2](02-installing.md) describes the installation.

- **Get GRACy from this fork**, with `git clone`, and update it with `git pull` and `bash install.sh`.
- **The installer uses Miniforge**, with conda-forge and bioconda only, instead of Miniconda and
  Anaconda's channels. It no longer adds Anaconda's `defaults` channel to your `~/.condarc`, and tells you
  if an older install did.
- **The tools are in six environments**, at fixed versions, most of them current. GRACy's own Python is
  3.12. Java comes with GRACy, so you no longer need it on your system.
- **It runs under WSL2 on Windows**, where SPAdes used to crash.
- **The installer checks the folder first**, and stops if its path has a space or a character the tools
  can't handle. The 2020 manual only advised against spaces.
- **It ends by saying whether everything installed**, and if not, what is missing. Running it again is
  safe: it brings every environment up to date and retries what failed.
- **It says why a part failed**, on screen, and names a full disk or quota and a missing network in plain
  words. Upstream GRACy only pointed to a log, which a full disk couldn't hold either.
- **It checks the free space before a fresh install**, and deletes its downloads once everything is
  installed.
- **`tests/harness/verify_toolchain.sh`** checks that every tool starts.
- It needs about 9 GB of free disk while installing, and keeps 7.1 GB.

## Launching and the windows

[Chapter 3](03-launching-and-the-gui.md) describes the windows.

- **The windows keep responding while a batch runs.** You no longer have to dismiss "not responding"
  messages. A window won't close during its batch: [stop it](03-launching-and-the-gui.md#stopping-a-batch)
  with Ctrl-C in the terminal.
- **Every module ends with a batch summary**, shown in a message and saved as `batch_summary.txt`. Each
  sample is **completed**, **completed with warnings** or **failed**. Upstream GRACy didn't check whether
  each tool worked, so a step could fail unnoticed. Now a failed sample leaves a `FAILED` file that says
  why, and a `tools.log` of every command run, and the other samples carry on.
- **Read files are paired by name**, not by their place in the list. A selection that can't be paired is
  refused ([How read files are paired](03-launching-and-the-gui.md#how-read-files-are-paired)).
- **Every read file is checked before it is used**, so a damaged or cut-short file fails its sample at
  once, instead of giving results from part of the reads ([chapter
  10](10-troubleshooting.md#the-input-check)).
- **The output folder's path is checked before anything runs**, and one the tools can't handle is
  refused with a message naming the characters ([Naming output folders and
  samples](03-launching-and-the-gui.md#naming-output-folders-and-samples)).
- **The folder you start GRACy from is left alone.** Upstream GRACy deleted `.sam`, `.bam` and `.jf`
  files there, moved any file whose name started with a sample's into the output folder, and put ENA
  submission's results there. Results go into the output folder you choose.
- **The windows follow your desktop's scaling**, and `GRACY_SCALE` sets the size ([chapter
  3](03-launching-and-the-gui.md#if-the-windows-are-too-small-or-too-large)).

## The modules

### Reads filtering

[Chapter 4](04-reads-filtering.md).

- **Your reads are never overwritten**, even if you choose their own folder as the output folder.
- **The adapters you enter are checked**: give both, of at least 6 bases. Upstream GRACy ignored a single
  or a short one without saying so.
- **Poly-G tails are trimmed** from the reads of two-colour sequencers (NextSeq, NovaSeq, MiSeq i100), where
  they aren't real sequence. GRACy decides for each sample, or you can set it yourself ([Poly-G
  trimming](04-reads-filtering.md#poly-g-trimming)). Upstream GRACy left them in the filtered reads.
- **The recoding file is checked** before anything runs, and any wrong line is named.
- **A sample with no HCMV reads completes with a warning** that says so, instead of an unclear failure.
- **The summary table** is correct (see [above](#results-you-made-with-upstream-gracy)).
- **One coverage plot per sample**, of the most-filtered reads, named after them
  ([The coverage plot](04-reads-filtering.md#the-coverage-plot)). Upstream GRACy drew two: one called
  `<sample>_covPlot`, said to be of the original reads but of the reads after host removal and trimming,
  and one always called `<sample>_nh_tr_dd_covPlot`, whichever tasks had run.

### Genotyping

[Chapter 5](05-genotyping.md).

- **Minimum genotype frequency is now Minimum genotype share**, 0.01 by default. It is the share of the
  gene's matching reads, whatever the sample's coverage. Upstream's setting (the 2020 manual's *detection
  threshold*) was measured against the coverage, and at usual coverage did nothing.
- **A genotype needs at least 2 of its k-mers**, and 1% of all its k-mers in the database.
- **Warnings**: a likely mixed infection, low coverage, low breadth (reads reaching too little of the
  genome, which a high average coverage can hide), 3 or more genes with no call, and no HCMV reads.
- **The log gives each genotype's k-mers**: how many were found, out of how many the database holds.
- **Number of threads works**, and genotyping needs far less memory: about 1 GB for a large sample, not
  9 GB.
- **Plot** works with any number of ID cards.

### De novo assembly

[Chapter 6](06-de-novo-assembly.md).

- **The confs can be made for you** from your read files, by **Create samples from reads…** in the window
  or by `make_confs.py` ([Creating the samples from read
  files](06-de-novo-assembly.md#creating-the-samples-from-read-files)). You no longer copy and edit
  `assembly.conf` by hand.
- **The conf is read by its names**, so the order of its lines doesn't matter, and every conf is checked
  before anything runs. Paths can be relative to the conf's folder. Two samples with the same
  `Project_name` are refused.
- **The genome comes with warnings**: a genome much shorter than Merlin, with its length (upstream
  delivered genomes of 94 kb without a word); gaps left open, with their positions in the genome; a missing
  end, or an overlong one, which runs on past the terminal *a* into repeat sequence; bases covered by fewer than 10 reads; and a region held twice, as in a mixed infection. A masked copy of
  the genome and a list of the poorly covered bases come with it.
- **A missing end is rebuilt from the fill reads** too, not only the assembly reads.
- **The memory setting is a limit**, called **Memory limit (GB)**. SPAdes keeps within it, and uses the
  **Number of threads** you choose. Upstream GRACy gave SPAdes neither, and the 2020 manual warned that
  choosing more memory than the computer had stopped the run ([Threads and
  memory](06-de-novo-assembly.md#threads-and-memory)).
- **Leave intermediate files = No** removes the files of every stage, not only the third.
- **The consensus counts up to 8,000 reads** at a position, not 250, and the same reads always give the
  same genome.
- **At low coverage the consensus corrects a base from 2 reads**, and counts read pairs up to 1,000 bases
  apart and pairs whose reads overlap past each other. Upstream GRACy needed about 5 reads that agreed, and
  left many pairs out, so a thin sample's genome kept bases that most of its reads contradicted: 46 in
  `merlin` at 10-fold, now 2 ([How much coverage is
  enough?](06-de-novo-assembly.md#how-much-coverage-is-enough)). An insertion or deletion still needs 8
  reads.
- **Blocks of `N` close together are joined before gap filling.** Upstream GRACy's gap filling could drop
  the bases between two blocks fewer than about 35 bases apart, or write some twice, so the genome could be a
  few bases short or long there ([Gaps left open](06-de-novo-assembly.md#gaps-left-open)).
- **Gap filling can no longer lose bases near the genome's ends.** With a gap within a few hundred bases of
  the start, upstream GRACy's gap filling could drop up to about 300 bases after it without a word. GRACy
  now notices, keeps the genome as it was before that gap filling, and logs it
  ([Gaps left open](06-de-novo-assembly.md#gaps-left-open)).
- **A fragmented assembly now scaffolds across the whole genome.** The scaffolder works from synteny
  blocks, and its largest block size sets the frame: contigs shorter than that are only ever fitted
  *between* contigs already placed, never past the ends. Upstream GRACy left the default largest block
  at 5,000 bases, so a sample whose contigs were mostly shorter lost most of itself — it delivered
  genomes of 94-95 kb without a word, or stopped with the scaffolder's own error. GRACy now scaffolds
  from 500- and 100-base blocks, and the same samples reach about Merlin's length.
- **A sample with too little of the genome assembled fails, and says so.** Below 150,000 bases supplied
  by the sample's own contigs there is nothing to build on, so the sample fails at stage 3 with a
  message about itself ([Too little of the genome
  assembled](06-de-novo-assembly.md#too-little-of-the-genome-assembled)). Upstream GRACy went on: in one
  case it delivered a 185 kb genome of which 27 kb was `N`, in 127 pieces, with an empty annotation file
  beside it, and reported none of that.
- **Stage 3 runs gap filling once fewer.** Upstream GRACy also filled the gaps of its separate assembly of the
  middle of the genome, then used the unfilled copy anyway. That run is gone, so assembly is a little faster;
  the genome is the same, as stage 3's gap filling of the whole genome still gets those gaps.

### Annotation

[Chapter 7](07-annotation.md).

- **Your genome stays where it is**, and nothing is written next to it.
- **The batch summary names each genome's missing genes, pseudogenes and incomplete genes.**
- **The warnings file** includes frameshifts, and its wording was corrected. Genes are always in the
  same order.
- **Gene finding is stricter**: a gene that isn't there is reported missing, not annotated on a weak
  match, and a gene cut short is no longer called valid. A gene that can't be aligned no longer makes
  the batch hang. Lowercase sequence and known non-ATG starts, such as `UL30A`'s, are handled.
- **If exonerate, the tool that places the genes, fails on a gene**, GRACy says so, and that gene is
  incomplete or missing; the rest of the genome is annotated as usual ([Exonerate
  failed](07-annotation.md#exonerate-failed)). Upstream GRACy didn't check whether it had worked.

### SNP calling

[Chapter 8](08-snp-calling.md).

- **New outputs**: the SNP table (`…_snpTable.txt`), and the alignment the SNPs were called from, with its
  index.
- **The reference's annotation and coding sequences are checked** against the genome, and SNP calling
  refuses files that don't belong together.
- **More of the reads count**: pairs from pieces of DNA up to 1,000 bases long, and pairs whose reads run
  past each other. Upstream GRACy left out both, about half the pairs in the test data, so it needed more
  coverage and missed rarer variants.
- **Warnings** for samples with too few usable reads, and for reads too short to use.
- Nothing is written next to your reference genome, which can be in a read-only folder.

### ENA submission

[Chapter 9](09-ena-submission.md).

- **You choose an output folder** for the record of the submission. Upstream GRACy used the folder you
  started it from. A folder that already holds a submission's records is refused.
- **The accession table is written as each accession arrives**, so a stopped batch keeps them. Existing
  samples get their own accessions, where upstream gave them all the last row's.
- **The sample table has a 15th column, the collection date**, which ENA has required since 2023. The
  date and country are checked before anything is sent ([The tables](09-ena-submission.md#the-tables)).
- **Any characters can go in the tables**, including `&`, `<` and quotes.
- **The window no longer waits on the terminal** during a submission.

## New

- **[Running the whole pipeline](11-running-the-whole-pipeline.md)**: `run_pipeline.py` takes a folder
  of reads through filtering, assembly, genotyping, annotation and SNP calling in one command, without
  windows, and can resume a run that was stopped.
- **This manual** replaces the 2020 PDF. It is in `docs/manual/`, and is kept up to date with GRACy. The
  2020 manual is kept, unchanged, as `operations/archive/GRACy-manual-v0.1-upstream-2020.pdf`.
