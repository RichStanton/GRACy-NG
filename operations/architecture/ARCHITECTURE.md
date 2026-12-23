# GRACy — Architecture Document

## Overview

**GRACy** (Genome Reconstruction and Annotation of Cytomegalovirus) is a desktop bioinformatics pipeline application for end-to-end HCMV (Human Cytomegalovirus) genome analysis. It wraps ~25 command-line bioinformatics tools in a two-layer GUI (Tkinter launcher + PyQt5 module windows) and runs them through a shell-free command runner (`toolrunner.py`, ADR-0004; originally `os.system()` calls). The application targets Linux HPC environments and wet-lab scientists who are not command-line proficient.

**Tech stack:** Python 3 (no Python 2 since #17), Tkinter, PyQt5, BioPython, Matplotlib, BLAST, Bowtie2, BWA, SPAdes, Lofreq, VarScan, Trim-galore, Jellyfish, Samtools, Seqtk, Fastuniq.

**Platform:** Linux only (no Windows/macOS support despite partial `sys.platform` checks).

---

## Glossary

Terms used in code, logs, UI and docs. Use these, not synonyms.

- **Sample**: one set of sequencing reads; the unit that completes (possibly with warnings) or
  fails in a batch. In assembly, a sample is described by one `.conf` file, identified by its
  `Project_name`, and gets its own output folder named after it. In the reads modules (reads
  filtering, genotyping, SNP calling) a sample is a read pair, identified by the read files' name
  prefix, and its files go straight into the batch folder, named after it. (Not "project" or
  "dataset".)
- **Genome**: the assembled consensus sequence a sample produces (`<Project_name>_genome.fasta`).
  A failed sample has no genome. Assembly delivers it to the batch folder only in stage 6, so a
  run with stage 6 off delivers none (an earlier run's may still be there). In annotation, the
  genome files given to it make up its batch, and each one completes or fails as a sample does
  (its summary still counts them as "samples").
- **Batch**: the set of samples (in annotation, genomes) selected together in one run of a module,
  processed one after another.
- **Run**: one use of the whole-pipeline command (`run_pipeline.py`) on a folder of reads, including any
  resumes. (Not "batch", which is one module's, or "job".)
- **Run record**: the file in a run's output folder that says which stages of the run have finished
  (`run_state.jsonl`). `--resume` carries on from it. (Not "checkpoint" or "state file".)
- **Batch folder**: the folder a batch's results and `batch_summary.txt` go in. Assembly uses the
  folder of the first `.conf` selected, with a sample folder per sample in it; reads filtering uses
  the output folder the user picks. (Not "working folder" or "working directory".)
- **Scratch folder**: where a module writes its temporary files during a run. Nothing in it is a
  result, and the module may delete anything in it, so it must never be a folder holding the
  user's own files. (Not "working folder" or "working directory".)
- **Run settings**: the choices that apply to a whole batch rather than to one sample (threads,
  memory, whether to keep intermediate files), made in the module's window or by whatever runs the
  batch. Never in a `.conf`: what's in a `.conf` describes one sample.
- **Intermediate file**: a file a pipeline stage writes for its own work, in the sample's stage
  folders, that the delivered genome, the reports a user reads and a re-run with stages switched off
  don't need. With "Leave intermediate files: No" (the default), they're removed when a sample
  completes; a failed sample keeps them for diagnosis. (Not "temporary file" or "scratch file".)
- **Repeat region**: parts of the HCMV genome present in more than one copy (the terminal and
  internal repeats and the *a* sequence). Positions there can't be placed uniquely by alignment, so
  variant comparisons exclude them. Each copy is a **repeat copy** (its counterpart: the partner
  copy). A genome's repeat copies are usually identical; where they differ, assembly's consensus
  may give both copies one copy's sequence or a mix of the two, so own-genome variant calls in a
  repeat region aren't trusted (#278). (Not "duplicate" or "mirror".)
- **Poly-G tail**: G bases at the end of a read that a two-colour sequencer (NextSeq, NovaSeq) called
  where it saw no signal, and which aren't the sample's sequence. SNP calling cuts each read's tail and
  nothing else: the longest stretch at its end, of at least 10 bases, at least 90% G (#337). C tails are cut
  the same way. (Not "polyN tail" or "G run".)
- **Two-colour sample**: a sample off a sequencer whose chemistry calls a base it saw no signal for as
  a G (NextSeq, NovaSeq, MiSeq i100), so its reads can carry poly-G tails. A **four-colour sample** (MiSeq,
  HiSeq) cannot: a G run in its reads is the sample's own sequence. Reads filtering trims poly-G tails
  only from a two-colour sample, deciding per sample (`polygdecision.py`, #417): the first read name's
  instrument, matched in full, where we hold read data for it (`M` + digits four-colour; `NB`, `VH`, `SH` +
  digits two-colour); otherwise the share of the first 1,000,000 reads of read 1 ending in a poly-G tail,
  two-colour at 0.1% or more. (Not "2-colour run" or "the chemistry".)
- **Assembly reads**: a sample's reads that are cleaned, assembled and used for every consensus
  (`Read*_toAssemble` in its conf).
- **Fill reads**: a sample's reads used only to close gaps (`Read*_toFill` in its conf), which may
  differ from the assembly reads. (Not "original reads" or "toFill reads".)
- **Template conf**: a `.conf` whose settings are copied into each sample's conf when a batch's
  confs are created from read files; its `Project_name` and read paths are ignored. (Not "default
  conf" or "master conf".)
- **Scaffold**: stage 3's result: the sample's contigs from de novo assembly, put in order and
  orientation against the reference, with an N block standing for the unknown sequence between each
  pair. Stages 4–6 make the genome from it. A scaffold with fewer than 150,000 known bases can't make
  a genome, and the sample fails at stage 3 (#407). What stage 2 makes are contigs, though SPAdes
  writes them to `scaffolds.fasta`. (Not "draft genome", "draft" or "main scaffold".)
- **Known base**: a base in a scaffold or genome that is A, C, G or T, so neither N nor another
  ambiguity code. A scaffold's known bases are the sequence the sample's own contigs supplied, before
  gap filling adds sequence from published strains (#407). (Not "unambiguous base" or "non-N base".)
- **Gap**: a stretch of a sample's genome that too few assembly reads cover; stage 5 (refine
  assembly) tries to close each one, except a gap within 3 kb of a genome end, which it reports
  without trying (the joiners need sequence on both sides). A gap is either **closed** (new sequence
  joined across it) or **left open**, and every gap left open is reported in `logFile.log`,
  with its position in the delivered genome. A
  genome's first and last few bases, where reads always run out (under 100 bp), aren't gaps. (Not
  "low-coverage range", "N range" or "region"; not "refined" or "filled".)
- **N block**: a run of `N` in a genome, standing for sequence the assembly doesn't know; its length is
  an estimate. Gap filling (stages 3 and 6) works on N blocks, and a **gap** left open is delivered as one.
  Two N blocks fewer than 50 bases apart are joined into one before gap filling (#383). (Not "N range" or
  "N run".)
- **Flank**: one of the two 1,000-base stretches a gap's joiners anchor to, each ending 500 bases short
  of the gap: the bases nearest a gap are themselves thinly covered, so they are left out. Stage 5 names
  a flank by its position in the scaffold it was cut from, which is how a joined piece and the files
  behind an open gap are named. (Not "shoulder", "edge" or "window".)
- **Elongation**: the walk stage 5 makes from one **flank** towards the other, a cycle at a time, each
  cycle adding the reads that hang off the end of what it has built so far. A gap is **closed** when the
  elongated piece reaches the far flank and the two are fused; elongation that reaches nothing new ends,
  and the gap is left open. (Not "extension", the word some log lines still use.)
- **Low-coverage stretch**: a part of a genome that fewer than 10 reads cover. In assembly, the delivered
  genome, counting the assembly reads or the fill reads, whichever are more (#297); it is listed beside the
  genome and is `N` in the **masked copy**. A **gap** is what stage 5 finds and tries to close (fewer than 3
  assembly reads); the two can overlap. In SNP calling, a part of the reference with fewer than 10 **usable
  reads**, where no SNP can be found (#338). (Not "low-depth region" or "thin region".)
- **Usable reads**: in SNP calling, the reads at a base that lofreq counts: properly paired, not duplicates,
  and with that base at or above the base-quality cutoff (#338). Properly paired means facing each other,
  from a fragment up to 1,000 bases long, or with reads that run past each other (#344; with bowtie2's
  defaults, 500 and not past). Fewer than all the reads that cover the base. (Not "depth" alone.)
- **SNP frequency**: the share of the reads at a base (properly paired, not duplicates, any base quality)
  that have the new base, from lofreq's `DP4`. It's what GRACy's SNP files report. Not lofreq's `AF`, which
  counts only new bases at or above the base-quality cutoff against all the reads, and so reads low (#362).
  (Not "AF" or "allele frequency"; a genotype's **share** is a different thing.)
- **Duplicate pair**: one of two or more read pairs that are probably copies of one DNA fragment. Reads
  filtering's deduplication finds them by identical sequences and keeps one; SNP calling's finds them by
  aligning to the same place, marks all but the best and ignores them, keeping them in the BAM (#340).
  (Not "PCR duplicate" alone: amplicon libraries have many pairs that align alike and are not copies.)
- **Most-filtered reads**: in reads filtering, the last read set a sample's tasks make: deduplicated if
  deduplication ran, else host-removed and/or trimmed, else the reads as given. Not necessarily the reads a
  later module is given: genotyping and SNP calling take the reads before deduplication. (Not "final
  reads".)
- **Missing end**: sequence the reference has before a sample genome's first base or after its last:
  the genome starts later or ends earlier than the reference, because no assembled sequence reached
  that far. Stage 6 tries to rebuild each end, then checks the delivered genome against Merlin: an
  end more than 1,000 bp shorter than Merlin's is reported in `logFile.log` (#116). Not a
  gap: a gap is in the genome but poorly covered, a missing end isn't in the genome at all; and not
  the under-100 bp edge taper, which is in the genome. A genome missing much more than an end is a
  **short genome**. (Not "truncated genome", "short end" or "lost end".)
- **Overlong end**: sequence before a sample genome's first base or after its last that the reference
  doesn't have there: the end runs on past the terminal *a* into repeat sequence that belongs inside the
  genome (at the 5' end, *c* repeat, the path the virus has at the internal *b′-a′-c′* junction and where
  genome copies join end to end). Stage 6 warns of an end more than 1,000 bp longer than Merlin's (#422);
  published genomes other than engineered ones are within about 700 bp. The opposite of a **missing end**,
  and not a **duplicated region**, which that check never looks for in the terminal repeats. (Not "long
  end", "extra end" or "overrun".)
- **Short genome**: a delivered genome under 90% of Merlin's length, counting every base, N included.
  Published HCMV genomes, lab strains with known deletions among them, are all 94% or more, so a short
  genome is missing sequence: at its ends, inside it, or both. Stage 6 warns of one with its length
  (#410). Not a **missing end**, which the end check measures only within 50 kb of each end, though a
  short genome often has one too. (Not "truncated genome" or "partial genome".)
- **Duplicated region**: a region an assembled genome holds twice, in the same direction, which no virus
  does: in a mixed infection, usually one strain's version and then the other's. Stage 6 looks for
  one in the delivered genome and warns of a possible mixed infection (#282). Not one of HCMV's own
  repeats (TRL/IRL, IRS/TRS), and not the second copy in the opposite direction that laboratory strains
  such as AD169 really have. (Not "repeat region" or "repeat".)
- **Warning**: something in a sample that completed which a person should check: a gap left open,
  a short genome, a missing end, an overlong end, an end that could not be checked, a duplicated region, low-coverage stretches, no
  reads that match HCMV, too little coverage to genotype safely, SPAdes runs that failed, intermediate files that could not all
  be removed, or genes that are missing, pseudogenes, incomplete, shortened or frameshifted. An unwelcome result is a
  warning; a problem with the user's files is a failure (#289). A sample's warnings are listed in its
  `logFile.log` (annotation's in its warnings file) and summed up in the batch summary; a sample with warnings still counts as completed.
  (Not "error" or "issue"; a failed sample has a FAILED marker, not warnings.)
- **Flank**: the 1 kb of genome on each side of a gap, 500 bp out from it, that the joiners work
  from: they grow a joined piece from the left flank until it reaches the right flank. A joined piece
  is used only if it starts in the left flank and ends in the right one. (Not "seed", "termini" or
  "scaffold end".)
- **Joined piece**: the sequence a joiner builds across a gap from the fill reads, running from the
  left flank to the right one; stage 5 splices it into the genome to close the gap, unless it is too
  short to use or doesn't start and end in its flanks. (Not "new bit" or "filled region".)
- **ID card**: a sample's genotyping result (`<sample>_1_IDCard.txt`): for each of the 13
  hypervariable genes, the genotypes whose k-mers the sample's reads carry, each with its share of
  the matching reads. The genotyping Plot action draws one ring per ID card.
- **Share**: the part of a gene's matching reads that match one genotype, from 0 to 1, over the genotypes
  reported for that gene. One under the **minimum genotype share** (0.01) isn't reported (#292). A share
  counts reads, not how much of the genotype was seen, so it is read beside that genotype's **k-mer
  coverage** and **reads per k-mer** (#406). (Not
  "frequency", "percentage" or "detection threshold".)
- **Mixed infection**: a sample holding more than one HCMV strain. Its assembly is still one consensus,
  which may blend the strains or hold a **duplicated region**. Genotyping flags a **likely mixed** sample, as a warning, when its ID
  card shows a second genotype at a share of 10% or more in at least 2 genes (#237). (Not "co-infection" or "multi-strain sample".)
- **Average coverage**: the mean number of a sample's reads at each reference position that at least
  one read reaches. Positions no read reaches are left out, so a sample with much of its genome
  unsequenced can still show a high average. Read it with the **breadth** (#293, #409). (Not "depth"
  alone.)
- **Breadth**: the share of the reference (Merlin) that at least one of a sample's reads covers: reads
  filtering's "percentage of bases covered". Because it is measured against Merlin, it never reaches
  100%: in the hypervariable genes, reads from a strain unlike Merlin don't align, so a fully sequenced
  sample reads about 94–99% (#409: 21 clinical samples), and how far short it falls depends on its
  strain, not on how deeply it was sequenced. A breadth well below that range means parts of the genome
  went unsequenced. In genotyping, under 85% warns that genes there may have no call, or a call on few of
  its k-mers (#409). (Not "coverage" or "completeness"; not k-mer coverage, which is of one genotype's
  k-mers.)
- **K-mer coverage**: the fraction of one genotype's own k-mers (in the k-mer database) found in a
  sample's reads. A genotype the sample really carries has high coverage; one called on a few stray
  k-mers has low coverage, whatever its share of the reads (#254). (Not "k-mer count" or "k-mer
  share": a share is of the matching reads, coverage is of the genotype's k-mers.)
- **Reads per k-mer**: a call's matching reads divided by however many of its genotype's k-mers they
  matched. Set against the same figure for the gene's main call, it separates a genotype the sample
  carries, whose reads spread over its k-mers as the main call's do, from one whose reads all pile onto
  a couple of k-mers that happen to sit where the sample is deeply covered (#406). It is read with the
  genotype's **k-mer coverage**, never alone: a genotype with few k-mers in the database shows a high
  figure whenever it is genuinely there, and only low coverage says the sample was not looked at
  properly. (Not "k-mer depth": depth, like coverage, is of sequencing.)
- **Unsupported call**: a genotype called beside a gene's main call whose share isn't backed by k-mers —
  its **reads per k-mer** is at least `unsupported_ratio` times the main call's *and* its **k-mer
  coverage** is at most `unsupported_coverage`. Dropped from the ID card, and named in the sample's log
  (#406). Both conditions are needed: a genotype with few k-mers in the database shows a high reads per
  k-mer whenever it is genuinely there. The rule measures a call against the gene's main call, so it
  never judges that call, nor a gene's only call (#409). (Not "false call": the rule says the evidence
  doesn't support the share, not that the genotype is absent from the patient.)
- **K-mer database**: the table of k-mers specific to each genotype of the 13 hypervariable genes,
  which genotyping looks for in a sample's reads. Specific to the sequences the database was built
  from: a strain outside them can carry another genotype's k-mer, so a match on its own doesn't put
  that genotype in the sample (#406). GRACy ships two (filtered, the default, and
  unfiltered); a user may choose their own.
- **Pseudogene**: in annotation, a gene whose coding sequence is interrupted by an early stop codon, or
  isn't a multiple of 3 bases long, even if it is also incomplete (#302). It is in the GFF and CDS files,
  marked `Pseudo`, and not in the proteins file. (Not "broken gene" or "interrupted gene".)
- **Incomplete gene**: in annotation, a gene whose start or stop codon wasn't found, or whose length is
  unusual, and that isn't a pseudogene. (Not "partial gene".)
- **Shortened gene**: in annotation, a gene that ends at an early stop codon and is still valid: at least 80%
  of a closely matching known version is left (#301). (Not "truncated gene" or "cut gene".)
- **Accession**: the identifier ENA gives an object it accepts: a project (`PRJEB…`), a sample
  (`ERS…`), a run (`ERR…`) or an experiment (`ERX…`). ENA submission lists each sample's in
  `accessionNumbersTable.txt`.
- **Test submission**: an ENA submission sent to ENA's test server, which discards it within 24
  hours; for checking a batch before submitting it for real.
- **Installation directory**: the folder GRACy was installed into (where `install.sh` was run).
  Every bundled tool, environment and module is found under it; it is fixed at install time, so
  moving it afterwards breaks the install. (Not "install path" or "install folder".)
- **Current env**: the environment under the installation directory that each bundled tool moves
  into once its upgrade has passed the agreed bar (#61); tools not yet upgraded stay in the `tools`
  env. (Not "new env" or "modern env".)

---

## Directory Structure

```
GRACy/
├── GRACy.py                        # Entry point — Tkinter main window launcher
├── install.sh                      # Bash installer (Miniforge, then each env from envs/<env>.lock)
├── envs/                           # one .yml + explicit .lock per conda env; lock.sh regenerates (ADR-0008)
├── LICENSE.txt                     # GPL3
├── README.md                       # Quick start; everything else is in docs/manual/ (#267)
├── docs/manual/                    # User manual: Markdown chapters, build.sh (PDF), screenshots.py (ADR-0009)
├── data/
│   ├── assembly.conf               # Example assembly config (`Key<TAB>value` lines)
│   ├── ENA submission worksheet.xlsx
│   └── merlinReference/            # HCMV Merlin strain reference genome
│       ├── hcmv_genome.fasta       # Reference sequence
│       ├── hcmv_genome.fasta.*     # BLAST indices
│       ├── *.bt2                   # Bowtie2 indices
│       └── merlinGenome_*.txt      # Segment annotations
├── src/
│   ├── .GRACy_main.py              # Tkinter UI definition (imported by GRACy.py)
│   ├── GUI/
│   │   ├── IconsFinal/             # 6 PNG module icons
│   │   └── *.jpg                   # Screenshot docs
│   └── scripts/
│       ├── utils/                  # Shared helpers (see Shared Utilities), e.g.
│       │   ├── biomodule.py        # reverseComplement(), ambiguityCode()
│       │   ├── toolrunner.py       # command runner (ADR-0004); batch.py: per-sample failover
│       │   ├── assemblyconf.py     # assembly .conf loader (#15); confs from reads (#191)
│       │   ├── assemblypipeline.py # the assembly pipeline, headless (#14, ADR-0007)
│       │   ├── fullpipeline.py     # every stage in one run, sample by sample (#234; CLI: scripts/run_pipeline.py)
│       │   ├── runrecord.py        # the whole-pipeline run's record, for --resume (#236)
│       │   ├── runlock.py          # one whole-pipeline run at a time in an output folder (#236)
│       │   ├── fastqcheck.py       # input FASTQ check (#86, ADR-0006)
│       │   ├── genemodels.py       # genes from a GFF and its genome, for SNP calling (#330)
│       │   ├── polytails.py        # SNP calling: each read's poly-G/C tail cut, nothing else (#337)
│       │   ├── usabledepth.py      # SNP calling: usable reads per base, low coverage warnings (#338)
│       │   ├── qualityfilter.py    # assembly stage 1 quality filtering (#106)
│       │   ├── pathcheck.py        # characters the tools can't handle in an output folder's path (#284)
│       │   ├── genomeends.py       # stage 6: missing-end check of the delivered genome (#116)
│       │   ├── duplicatedregions.py # stage 6: is a region in the delivered genome twice (#282)
│       │   ├── assemblylimits.py   # what the threads and memory settings allow; failed SPAdes runs (#298)
│       │   ├── lowcoverage.py      # stage 6: low-coverage stretches of the delivered genome (#297)
│       │   ├── endrebuild.py       # stage 6: an end's rebuild, retried with the fill reads (#122)
│       │   ├── intermediates.py    # removes a completed sample's intermediate files (#129)
│       │   ├── launcher.py         # starts modules (#16); launcher layout (#108)
│       │   └── uiscale.py          # GUI scale factor for high-DPI displays (#108)
│       ├── readsFiltering/
│       │   ├── readsFilteringQt.py # PyQt5 GUI for read QC
│       │   └── utils/changeHeaderFormat.py
│       ├── assembly/
│       │   ├── assemblyQt.py       # PyQt5 window over utils/assemblypipeline.py (#14)
│       │   ├── assembly.conf       # Config template
│       │   └── utils/              # 17 utility scripts (see below)
│       ├── genotyping/
│       │   ├── genotypingQt.py     # PyQt5 GUI
│       │   ├── fastaFiles/         # Species reference sequences
│       │   └── kmerDB/             # Pre-built k-mer databases
│       ├── snpCalling/
│       │   ├── snpCallingQt.py     # PyQt5 GUI (the pipeline is utils/snpcallingpipeline.py, #135)
│       │   └── utils/
│       │       ├── buildTable.py
│       │       ├── plotHeatmap.py
│       │       └── polyAn.py             # SNP effects and frequencies
│       ├── annotation/
│       │   ├── annotationQt.py     # PyQt5 GUI (the pipeline is utils/annotationpipeline.py, #136)
│       │   ├── lncRNA_annotation.py
│       │   └── proteinDB/          # BLAST protein DBs for ~20 HCMV genes
│       └── dbsubmission/
│           ├── dbsubmission.py     # ENA database submission
│           ├── dbsubmissionQt.py   # PyQt5 GUI
│           └── utils/annotationChecklist.txt
└── testDataset/                    # Intended test data (currently empty)
```

### Assembly Utilities (`src/scripts/assembly/utils/`)

| File | Purpose |
|------|---------|
| `scaffold_builder.py` | Needleman-Wunsch reference-guided scaffolding |
| `completeGenome2.py` | Reconstructs the genome's 5′/3′ ends (stage 6): each end with the quality-filtered assembly reads, then, if that fails (no joined piece, or one that can't be fused on), the raw fill reads (`utils/endrebuild.py`, #122; an end from the fill reads gets a `logFile.log` line); the old `completeGenome.py` was dead code, deleted in #60. The delivered genome's ends are then checked by `src/scripts/utils/genomeends.py` (#116) |
| `joinScaffolds.py` / `joinScaffolds_careful.py` | Scaffold joining (stage 5); the unused `joinScaffolds_trivial.py` was deleted in #60. A gap stage 5 leaves open (both joiners failed, #99; the joined piece is 1,600 bp or less, #102, or doesn't start and end in its flanks, #112; or it lies within 3 kb of a genome end and isn't tried, #103) is listed in `notRefined.txt`, with its position in the `finalScaffold.fasta` beside it. Stage 5's line in `logFile.log` only counts the gaps. Stage 6 rebuilds the ends, so once the genome is delivered it writes the warning with each gap's position there (#296), found by an exact search for the 100 bp on each side, or up to 3 kb further out; one it can't place stays listed. It reads `notRefined.txt` whether or not stage 5 ran this time. The lines come from `src/scripts/utils/gapreport.py` |
| `cleanSoftAndUnmapped.py` | SAM/BAM filtering (remove soft-clipped + unmapped) |
| `getBestAssembly.py` | Rank assemblies by N50 metric |
| `varscanFilter.py` | VCF variant filtering |
| `changeHeaderFormat.py` | FASTA header normalization |
| (9 others) | Minor preprocessing/formatting helpers |

---

## Application Startup & Process Model

```
User runs: ./GRACy.py
    │
    └─→ GRACy.py (Tkinter)
            └─→ src/.GRACy_main.py (UI window class: Toplevel1)
                    │
                    ├─ Reads INSTALLATION_DIRECTORY from sys.argv[1]
                    │   (set by install.sh shebang rewrite)
                    │
                    ├─ Scales its window, buttons and icons by one factor (#108; utils/uiscale.py,
                    │   launcher.layout())
                    │
                    └─ 6 clickable module buttons, each starts (no shell, #16; utils/launcher.py):
                       [<installDir>/src/condaApp/bin/python, <installDir>/src/scripts/<module>/<module>Qt.py, <installDir>]
                       (each a SEPARATE Python process; finished ones reaped every 5 s)
```

**Display scaling (#108):** every window places its widgets at fixed pixels, so GRACy scales each
window as a whole. `uiscale.py` picks one factor: `GRACY_SCALE` if the user set it, else a
`QT_SCALE_FACTOR` the user set, else the desktop's `Xft.dpi` ÷ 96 (Linux display scaling, read
through libX11; never below 1), else 1. Each module calls `uiscale.apply_qt_scaling()` before it
creates its `QApplication`: that sets `QT_SCALE_FACTOR` to the factor and `QT_FONT_DPI=96`, so text
is scaled once with its widgets, not again by the desktop's font DPI. Qt 5.9's own
`AA_EnableHighDpiScaling` isn't used (it rounds to whole numbers). The launcher (Tk) lays itself out
from `launcher.layout(factor)` and sets Tk's scaling to match. One factor covers the whole screen.

**Critical design point:** Each module runs as an independent child process. There is no shared in-memory state between modules — they communicate via files on disk. The `installDir` path is passed as `sys.argv[1]` to every child so they can locate bundled databases and reference files.

---

## Six Pipeline Modules

### Module 1 — Reads Filtering (`readsFiltering/`)

**Entry:** `readsFilteringQt.py` (the window) → `utils/readsfilteringpipeline.py`'s `filter_batch()`,
which runs without a window (#133, ADR-0007's shape). Each sample's steps are one private function each,
in order (copy reads, Merlin alignment of the original reads, host removal, trimming, deduplication,
Merlin alignment of the filtered and deduplicated reads, outputs), sharing a `_Sample` as assembly's
stages do (#161). The window pairs the selected FASTQs and builds
the run settings; `check_inputs()` holds the checks made before a run. Since #146 that includes the
recoding table (`read_recoding_table()`, the one parser; blank lines skipped): with recoding on, a table
that can't be read, lines without a tab, or, for the selected read-1 files only, a file missing from it,
a new name that isn't a read-1 name, two samples given one name, or a file listed twice with different
names is one Warning naming every fault, and nothing runs (before, these crashed the batch or failed
samples late, with no marker). Since #287 a batch never replaces a reads file: it is refused if a file it
would write is already in the output folder, selected or not, or if two samples would write the same one.
`reads_files()` gives those names to both the check and the steps. Logs, plots and summaries are still
replaced. A failed sample delivers no reads, so it can be run again in the same folder. A sample with no HCMV reads
**completes with a warning** (#289): zeros in the summary table, no plot for those reads, and its filtered
reads. So does one whose reads were all removed: the later steps are skipped and its reads files are empty.
Either way `SampleResult.no_reads` says why the later modules have nothing to work on. Every read set is aligned to
Merlin for its summary rows, but only the most-filtered reads get a coverage plot, named after them (#400;
`_merlin_statistics`'s `plot`); if they match no HCMV there is none, whatever an earlier set had. The plot is drawn by
`utils/coverageplot.py` (matplotlib's object API, no pyplot or Qt) and sample prefixes come from
`utils/readpairs.py`. **Read pairs:** since #145 all four read windows (reads filtering, genotyping, SNP
calling, ENA submission) pair the chosen files with `readpairs.pair_reads()`, by name: a file counts
only if its name ends with `_1`/`_2` or `_R1_001`/`_R2_001` plus `.fastq` or `.fq` (`.gz` for ENA),
and mates share the prefix, style and extension. Any file that can't be paired, or two pairs giving one
sample, refuses the whole selection with a Warning naming them; before, neighbours in the list were
paired by position, so a stray file silently mispaired the rest. Since #138 the window runs the batch on a worker thread (`utils/qtbatch.py`, as
assembly's does since #126), so it stays responsive. Since #144 each window batch works in its own
**scratch folder**, a fresh hidden `.scratch_readsfiltering_XXXX` inside the output folder, made and
removed (on a finish or a crash) by `utils/scratchfolder.py`; before, it worked in the folder GRACy was
started from, where it deleted every `*.bam`/`*.sam` and moved `<sample>*` files into the output folder.
The smoke harness calls `filter_batch()` directly, or through the window with `--via-window`. (The module's non-Qt twin
`readsQualityCheck.py` was dead and was deleted in #46.)

**What it does:**
- Trims adapters and low-quality ends from raw FASTQ reads (Trim Galore 2.x, its poly-G trimming off: #215)
- Filters by minimum mean quality, minimum length, uniqueness
- Removes duplicate reads (Fastuniq)
- Normalizes FASTA headers (`changeHeaderFormat.py`)

**Inputs:** Raw FASTQ paired-end reads (R1, R2)  
**Outputs:** Filtered FASTQ files, QC report

---

### Module 2 — Assembly (`assembly/`)

**Entry:** `assemblyQt.py` (the window) → `utils/assemblypipeline.py`'s `assemble_batch()`, which
runs without a window (#14, [ADR-0007](../decisions/ADR-0007-headless-assembly-pipeline.md)). The
smoke harness and scripts call `assemble_batch()` directly.

**What it does (in order):**
1. Subsamples reads at multiple depths to find optimal coverage
2. Runs SPAdes de novo assembler at each depth
3. Ranks resulting assemblies by N50 (`getBestAssembly.py`)
4. Selects best assembly and proceeds to scaffolding
5. Aligns reads to reference with Bowtie2/BWA
6. Builds reference-guided scaffolds (`scaffold_builder.py` — custom Needleman-Wunsch)
7. Joins scaffolds into a draft genome (`joinScaffolds*.py`)
8. Fills gaps using original reads (`completeGenome2.py`)
9. Calls first consensus (stage 4) on three portions of the genome (1–15,001, 15,001–(length−10,000),
   the rest), each through one `consensusPortion()` (VarScan; #60)
10. Refines, then calls the second consensus (stage 6) the same way, plus a whole-genome pass that applies
   only insertions and deletions (`varscanFilter.py -g 1`)
11. Writes final assembly FASTA + BAM + VCF

**How much evidence a correction needs** (#321, ADR-0012). A single-base change needs 2 reads for it and more
for it than against: varscan runs with `--p-value 1 --min-coverage 2` (its defaults wanted 8 reads, and about 5
agreeing ones), and `varscanFilter.py` keeps `AD > RD`. Without `-g` it also drops an insertion or deletion with
fewer than 8 reads of good quality (`DP`) or a p-value above 0.01, the evidence varscan's defaults asked for. The
correction alignments (each portion and the whole-genome pass) use bowtie2 `-X 1000 --dovetail`
(`alignment.PILEUP_PAIRS`): with bowtie2's defaults, mpileup left out pairs over 500 bases apart and pairs whose
reads run past each other, up to 72% of a clinical sample's pairs. The other alignments keep bowtie2's defaults.

**N blocks close together are merged before gap filling** (#383). GapFiller (v1.11) runs twice: on
stage 3's genome and on stage 6's (`assemblypipeline.gap_fill`). (A third run, on stage 3's scaffold across the
central repeats in `createCenterScaffold.py`, was removed in #391: its output was never read back, so the
unfilled piece was always spliced in, and the whole-genome run gets the same gaps.) It cuts 10 bases from each side of every N block. Two blocks up to 20 bases
apart lost the bases between them; further apart, up to 35 at 4-fold, sequence was repeated or lost; and the
damage threw off gaps further along the genome. So `nblocks.merge_close` first merges blocks fewer than 50
bases apart into one block of the same length, and each merge gets a `logFile.log` line. #321's 2-read corrections made such blocks more likely: they can
fill a few bases inside a block. Another GapFiller fault remains: two extensions that overlap but aren't
joined leave one `N` with a few bases written twice (#387, documented in the manual, not fixed).

**GapFiller's output is checked at the genome's ends** (#384). A gap within a few hundred bases of the start
makes GapFiller (v1.11) lose bases *after* the gap: on Merlin, a gap 5 to 400 bases in lost 45 to 295 bases,
at 600 none; the bases before the gap are never changed. So `assemblypipeline.gap_fill` (stages 3 and 6)
checks with `gapends.ends_changed` that every stretch between gaps in the genome's first and last 1,000
bases is still in the output, in order, less the 10 bases GapFiller trims next to each gap. If not, the
output is moved aside (`standard_output.gapfilled.final.fa.rejected`), one `logFile.log` line is written, and
`gap_fill` returns the genome as given, with its gaps, to carry forward. The 10 trimmed bases are its blind
spot.

**Repeat copies that differ are not kept apart** (#278). The consensus decides each position alone:
`varscanFilter.py` keeps an SNV only when more reads carry the alternate base than the reference one
(`AD > RD`). In stage 4 the scaffold usually holds one copy of a repeat, so both copies' reads pile onto
it, and where the copies differ each position is close to a coin flip. The result can mix the copies:
in the merlinVar golden (195,862 and 195,870) an 84:84 tie and an 87:80 majority gave C…C, a
combination in no read (they carry C…G or G…C). Stage 6 then builds the genome's end from that copy.
Only a sample whose copies really differ is affected. merlinVar's do, because its SNPs were simulated
independently in each copy. To test a sample, hide one copy, map the reads, and look for variants at
20–80% in the copy left: merlinVar has 79, merlin none, and a single-strain clinical sample none in its
2.5 kb repeat, so the method was left as it is. A mixed infection can't be tested this way (its strains
differ there too). Variants called against a sample's own genome don't show it reliably either: where
the consensus made the copies identical, reads can't be placed.

**Config file (`assembly.conf`) key parameters** (read by key, any order; see Configuration Parsing):
```
Project_name, Read1_toAssemble, Read2_toAssemble
Read1_toFill, Read2_toFill
Reads_quality_filter=[yes/no], minQualMean, trimLeft, minLen
Denovo_assembly=[yes/no]
Scaffolding=[yes/no]
First_Consensus_call=[yes/no]
Second_consensus_call=[yes/no]
Refine_assembly=[yes/no]
```

**Inputs:** Filtered FASTQ (R1, R2), optional config file  
**Outputs:** `*_scaffolds.fasta`, `*.bam`, `*.vcf`, coverage plots, N50 plots

---

### Module 3 — Genotyping (`genotyping/`)

**Entry:** `genotypingQt.py` (the window) → `utils/genotypingpipeline.py`'s `genotype_batch()`, which
runs without a window (#134, ADR-0007's shape). The window pairs the selected FASTQs, checks its three
numbers, and builds the run settings; `check_inputs()` holds the checks made before a run. The batch
sorts the pairs. Since #139 the window runs the batch on a worker thread (`utils/qtbatch.py`, as
assembly's does since #126), so it stays responsive. Until #175 it stalled for 1–5 s at a time while a sample loaded its k-mers:
every k-mer of every read, both orientations, was kept with its reads, millions of keys the garbage
collector walked while the worker held the GIL. Now `_reads_kmers` keeps only the database's k-mers
and their reverse complements, the only ones looked up (same reads, same order: the ID cards are
unchanged); on the smoke data the longest GUI gap fell from up to 2.3 s to 1.1–1.5 s, the run from
~72 s to ~36 s and the peak memory from 1.1 GB to 0.27 GB; Plot is disabled during a batch and still draws on
the GUI thread (under a second). Since #152 each window batch works in its own **scratch folder**, a
fresh hidden `.scratch_genotyping_XXXX` inside the output folder (`utils/scratchfolder.py`, as reads
filtering's since #144), removed on a finish or a crash with a failed sample's partial ID card; before,
it worked in the folder GRACy was started from, where it deleted every `*.jf`, `counts.txt`, `null` and
`alignmenthsbfy43223.*`. The smoke harness calls `genotype_batch()` directly, or through the
window with `--via-window`.

**What it does,** per sample (a read pair):
- Deduplicates the reads (`fastuniq`).
- Aligns them to the HCMV reference (`fastaFiles/hcmvReference`, bowtie2 `-p <threads>`, #149) for the average depth, which
  the log window and the sample's log show; it plays no part in the calls since #292, but a low one is
  warned of (#293, below).
- Counts 17-mers in both read files with one jellyfish count (`count -m 17 -s 100M -t <threads> -C
  <dedup_1> <dedup_2>`, into `mer_counts.jf`), with no `merge` (#249: each mate had its own count, then
  `merge`, which refuses hashes that doubled to different sizes, so a large sample with uneven mates
  failed). The merge's output was also not marked canonical, so a query found a database k-mer only
  if it was written in canonical form and about half were never counted; one `-C` count looks each up
  on either strand. `-s` is only the initial hash size (`JELLYFISH_HASH_SIZE`), doubled as needed, so it never
  changes the counts; the smoke reads peak at ~367 MB (#149; it was `-s 6G -t 8`, ~9.3 GB, and the
  threads entry did nothing), a 5.98 M-pair clinical sample at 1.08 GB.
- For each of 13 hypervariable genes (RL5A … UL146), queries the k-mers of each known genotype from
  the k-mer database (`kmerDB/mainDB_seqs_filtered.txt` by default; `mainDB_seqs.txt`,
  `mainDB_stats.txt` and `ambiguousKmers.txt` are also there, but the code reads only the chosen
  database). `mainDB_seqs_filtered.txt` is `mainDB_seqs.txt` with the ambiguous k-mers
  (`ambiguousKmers.txt`) and about 4,100 others removed; how the others were chosen isn't recorded.
  A genotype counts when its k-mers are seen more than "minimum number of reads" times, on enough of
  its own k-mers (#254, `judge_calls`): a **k-mer coverage** (those k-mers found / the genotype's k-mers in the database) of at
  least `min_kmer_coverage` (0.01; set low so low-proportion variants still show: it keeps every real
  minor of a smoke mixture with PAV11 at 5%, the lowest at 0.017, and 0.02 would not), and at least `min_kmers` (2) of them, or all of a genotype's that
  has fewer (ul73 G4C has 1). Both are `RunSettings` only, not in the window. A dropped call is left
  off the ID card, the kept calls' shares are recomputed over their reads, and the sample's log names
  it (`ul74: GX dropped, k-mer coverage 0.005 (150 of 27650 k-mers), below 0.05`). Before #254 one
  stray k-mer could call a genotype: merlinVar's ul73 was G3B on 1 of its 118 k-mers.
  Each genotype left must then hold at least `min_share` (0.01, the window's "Minimum genotype share")
  of their reads (#292); one that doesn't is dropped and named the same way (`ul9: G4 dropped, share
  0.003, below 0.01`), and the shares are recomputed. Until #292 the setting was a "minimum frequency"
  (0.02) multiplied by the average depth, so the same share was reported in a shallow sample and
  hidden in a deep one. `check_inputs` accepts only 0 to 1; 0 reports every share.

**Inputs:** paired-end FASTQ files, a k-mer database, minimum reads, minimum genotype share. Since #151
"Change DB" opens a file dialog in `kmerDB/`: a database there shows as its bare name (typed names work
as before), any other as its full path, so a user's own database needn't be copied into the install;
`check_inputs` refuses a database file that doesn't exist, before any sample runs.
**Outputs** (in the batch folder): an **ID card** per sample (`<sample>_1_IDCard.txt`: per gene,
genotype, share of matching reads, total reads, matched k-mers), `<sample>_1_logFile.txt`,
`<sample>_1_tools.log`, and `batch_summary.txt`.
**No HCMV reads** (#289): a sample in which no read matches Merlin completes with a warning and an ID card
with no genotypes; its k-mers aren't counted.
**A thin sample** (#293) completes with up to two warnings (`thin_warnings()`): an average coverage below
`low_coverage` (40: `low coverage (13.1-fold, below 40): genotypes, or a second strain, could be missed`), and
`no_call_min_genes` (3) or more genes with no call on the ID card (`no call in 4 of 13 genes (ul9, …)`),
which also catches a patchy sample, since the average is over covered bases only. On thinned samples a 20%
second strain was still flagged at 40-fold and missed at 25, where all 13 genes were called, so genes alone
would warn too late. Both numbers are `RunSettings` fields, not in the window.
**Likely mixed infection** (#237): from each finished ID card, `likely_mixed()` flags a sample with at
least `mixed_min_genes` (2) genes each having a second genotype at `mixed_min_share` (0.10) or more, in
any genes. A flagged sample completes **with a warning** ("likely mixed infection: N genes with 2+
genotypes (gene G1 0.62/G4B 0.38, …)"), so the dialog is a Warning and `batch_summary.txt` lists it; its
log lists every gene with 2+ genotypes and the verdict (nothing when there are none). The ID card, and
every other output, is unchanged. The two numbers are `RunSettings` fields, not in the window.

**Plot** (a separate action): draws chosen ID cards as concentric pie rings, one per sample, into
`<output folder>/<name>.png`. The drawing is `utils/genotypeplot.py`'s `plot_genotypes()` (matplotlib's
object API, no pyplot or Qt, #134); the window keeps the folder check and the two dialogs. Any number
of cards is drawn (#168): up to 14 the rings step 0.07 and the names 0.05, as before (the PNG is
byte-identical); from 15 the ring step is 0.95/n and the name step 0.85/n with a smaller font (the
15th ring's radius went negative, a `ValueError` that aborted the window). A cancelled file or name
dialog, or a blank name, draws nothing; a drawing error (a file that isn't an ID card, say) is a
Warning titled "Plot", with the traceback in the log area and the terminal, not an abort. Plot runs
on the GUI thread.

---

### Module 4 — SNP Calling (`snpCalling/`)

**Entry:** `snpCallingQt.py` (the window) → `utils/snpcallingpipeline.py`'s `call_snps_batch()`, which
runs without a window (#135, ADR-0007's shape). The window pairs the selected FASTQs and builds the run
settings (threads, base quality, deduplication, the reference, its GFF and CDS, the output folder);
`check_inputs()` holds today's five checks, in today's order. The window gives each batch a fresh
`.scratch_snpcalling_*` folder inside the output folder (`utils/scratchfolder.py`, as the other windows;
before #341 it was the folder GRACy was started from). Samples run in selection order, each in a
`sample_tempFolder` in the scratch folder, where the tools see **plain names only** (#341, as #284 did for
assembly): the reads linked as `reads_1/2.fastq`, the reference copied as `reference.fasta`, every file
`sample_…`, so inputs and folders can be called anything. Only the results carry the sample's name: the VCF
is renamed after lofreq, before the Python annotation steps, as `buildTable.py` heads the table's column with
it. The reference copy is indexed there (`samtools faidx`, lofreq `-f`), so nothing is written beside the
user's FASTA, whose folder may be read-only; `restore_reference()` puts the user's path back in the VCF
header (#155). The smoke harness maps the plain names in the BAM's `@PG` lines and lofreq's `##source` back
to the old ones, so the goldens didn't change. Since #140 the window runs the batch on a
worker thread (`utils/qtbatch.py`, as assembly's does since #126), so it stays responsive. The smoke
harness calls `call_snps_batch()` directly, or through the window with `--via-window`.

**What it does:**
- Cleans the reads (trim_galore, its own poly-G trimming off since #215; prinseq), then cuts each read's **poly-G/C tail** and nothing else
  (`utils/polytails.py`, in-process, #337), dropping pairs with a read under 80 afterwards; one line in the
  sample's log says how many. Until #337, `trimPolyN.py` also cut the last 40 bases of every read, so reads
  under 120 bases gave no SNPs
- Aligns the reads to the chosen reference (Bowtie2, end to end, `alignment.PILEUP_PAIRS`: `-X 1000 --dovetail`, as
  assembly's consensus does, #321/#344, ADR-0012). With bowtie2's defaults (500 bases, no dovetailing) lofreq
  left out about half the test pairs
- Marks duplicates (picard) unless deduplication is off, so the setting is picard's alone (#340: fastuniq
  removed identical pairs either way, so No still collapsed them). The log gets `duplicates_line()`, read
  from picard's metrics (marked pairs of pairs examined), or `DUPLICATES_KEPT`; no warning
- Calls SNPs with lofreq and its default filter: no indels, and only properly paired reads count
- **Counts the usable reads** at each base (#338, `utils/usabledepth.py`): `samtools view -f 2 | samtools
  depth -aa -q <base quality>` on the BAM lofreq called from, so proper pairs, no duplicates or secondary
  alignments, bases at the cutoff. lofreq's read options come from the same module
  (`lofreq_options()`), so the two can't drift apart (#344 widened what counts as proper instead). The log always gets the
  median, the share under 10 (lofreq's `--cov-min`), each low-coverage stretch and each gene (CDS bases)
  in one. The sample completes with a warning when more than 5% is under 10, or with `no reads match the
  reference (...)` when no base has a usable read
- **Checks that the three files belong together** (#330), for each sample, in stage "input check" before
  any tool runs: `utils/genemodels.py`'s `check_files()` reads each gene's bases from the reference genome at
  the GFF's positions and compares them with the CDS file (a missing stop codon is allowed, as annotations made
  before #324 lack some). Under half the genes matching fails the sample: files from different genomes match
  almost none. Otherwise the genes that differ are named in the log and the batch summary. The CDS file is
  used for nothing else.
- Works out each SNP's effect (`polyAn.py`, despite its name) and its frequency. The codons come from the
  reference genome at the GFF's positions, a minus-strand gene's exons counted from the highest (#330;
  they came from the CDS file with the exons counted from the lowest, so every effect in a minus-strand gene
  with introns was wrong). Pseudogenes and incomplete genes have no `CDS` lines, so no effects.
- Builds SNP comparison table (`buildTable.py`)

`plotHeatmap.py` is in the folder but nothing calls it.

**Inputs:** FASTQ read pairs, a reference FASTA with its GFF and CDS  
**Outputs:** Per sample: VCF,
`_snpEffect.txt`, `_snpFreq.txt`, `<sample>_snpTable.txt` (#73) and `<sample>_alignment_sorted.bam` + `.bai`,
the BAM lofreq called from (duplicate-marked when deduplication is on, #82).

---

### Module 5 — Annotation (`annotation/`)

**Entry:** `annotationQt.py` (the window) → `utils/annotationpipeline.py`'s `annotate_batch()`, which
runs without a window (#136, ADR-0007's shape), then `lncRNA_annotation.py`. The window passes the
selected genome FASTAs and the run settings (the output folder); `check_inputs()` holds today's two
checks. Genomes run in selection order, in the scratch folder. Since #141 the window runs the batch on
a worker thread (`utils/qtbatch.py`, as assembly's does since #126), so it stays responsive. Since #160
each window batch works in its own **scratch folder**, a fresh hidden `.scratch_annotation_XXXX` inside
the output folder (`utils/scratchfolder.py`, as #144 and #152), removed on a finish or a crash; before,
it worked in the folder GRACy was started from, where `_deliver`'s `<genome file name>*` could move the
input genome itself (and any file named after it) into the output folder. Every tool gets a copy of the
genome, `<scratch>/input/genome.fasta` (`_input_copy`; a plain name, as `makeblastdb` can't read a file
with a space in its name, #284), so the BLAST databases (the pipeline's and the
lncRNA script's) are written beside the copy, never beside the user's genome. The copy's sequence is in
capitals (#303), as codons are compared in capitals; the output names still
come from the user's file name. The smoke
harness calls `annotate_batch()` directly, or through the window with `--via-window`. *(Corrected 2026-12-06: there is no `annotation.py`.)*

**What it does,** per genome, in stages (`ctx.stage`):
- **gene models** (`_gene_models`): for each of the 170 loci in `proteinDB/` (`<locus>_models.fasta`,
  in sorted file-name order, #246: `listdir()`'s order differed between filesystems, so the same genome
  gave its records in a different order on each machine), `_annotate_locus` runs `makeblastdb` + `tblastn` to choose the best model,
  `exonerate` for its structure, then rebuilds the exons and CDS and searches for start and stop
  codons, with a second, refining pass (~990 lines in one function; splitting it is #158). The BLAST
  database is built once per genome, before the loop, beside the genome's copy (#160; it was rebuilt for
  every locus, beside the user's genome). Every locus is annotated: the
  first pass's negative-strand downstream start search had its stop-codon check after its loop (in
  the original, a `break` that ended the loop over the loci when the window ended on a stop, and a
  search that ran past stops); since #167 the check is inside the loop, as in the other three start
  searches, so that search stops at the first stop codon and the locus goes to refinement.
  A locus with no alignment (no tblastn hit, or no exonerate alignment in the first or the refining
  pass) is a **missing gene** (#186): `_annotate_locus` raises `MissingLocus`, `_gene_models` writes
  `Missing gene: locus <X> did not provide any alignment` to the warnings file and the log, skips it and
  goes on, and the genome completes with one batch-summary warning (`2 loci missing: UL128, RL13`).
  Before, no hit failed the whole genome (`IndexError`), and no exonerate alignment hung it forever: the
  end-of-file guards waited for `readline()` to return `None`, which it never does. Exonerate's
  frameshift notes for the model that's written (a refinement starts afresh) go in the locus's block of
  the warnings file, one line per exon (`Frameshift in exon <start>-<end> (<n> frameshift(s), from
  exonerate)`), and the genome gets one batch-summary warning (`2 loci with frameshifts: …`); the GFF
  and CDS are unchanged (#190: they were collected and never written).
  Each locus's warnings are one paragraph, with one blank line after it and none before (#246:
  `_gene_models` collects them per locus and writes them as one). Before, the refinement's lines and
  the missing-gene message ended with no blank line, so the next locus's messages joined their
  paragraph, and a refined locus whose CDS failed its check had its block written twice, the second
  copy with another wording of the outcome ("An imcoplete ORF has been found …"); it is written once.
  A locus whose best tblastn hit has an e-value above `MAX_EVALUE` (1e-10) is a missing gene too
  (#212): absent genes were annotated wherever a noise hit landed (real genes measure 1.7e-16 or lower
  on 9 strains; absent ones 8.8e-05 or higher). Every start and stop codon search is bounded at the
  genome's edges (`_codon_at`; reaching one counts as not found, with a note): unbounded, negative
  slice indices wrapped round to the genome's end (UL29 at -297). `_CheckedGff` refuses any feature
  outside 1..genome length, failing the genome loudly. Each search reads a window of the model's length
  minus the gene's, plus 30 codons (`_window`, none if the gene is longer still); one that runs out of
  it says so (`- No start/stop codon within N codons upstream/downstream!`, #260: it wrote nothing), and
  pass 1's negative-strand stop search sets `foundStopCodon` to False before searching, as the other
  three do (it didn't, so a stop it never found was written as a valid ORF: UL26 on merlinVar).
  A gene's start is ATG or its known alternative (`ALTERNATIVE_STARTS`, `is_start`; #216): UL30A's ACG,
  from Merlin's GenBank record, translated with Met first (`translate_cds`). Both strands search for a
  start only when the CDS doesn't begin with one; the negative strand's condition (`not ATG or not
  (TTG and RL6)`) was always true, and its RL6 TTG exception never ran.
  A gene is complete (CDS, not `misc_feature`) when its start and stop are found and its length is
  within 10 aa of **any distinct model among the locus's tblastn hits** (`_fits_a_model`; #221), not
  only the picked one, which can be an outlier (Merlin's RL5A against a 111-aa model, UL32 against a
  1294-aa one). The picked model, the one exonerate aligns, is unchanged. Pass 1 also refuses a start
  moved 5 codons or more; pass 2 doesn't. Both passes' searches behave alike on both strands (#223:
  pass 2's positive-strand downstream start search read empty codons, so it never found a start; the
  positive-strand stop search moved the first exon's end, not the last's, stretching spliced genes).
  **Early stops** (#300): `_check_early_stop` looks at the CDS's first in-frame stop before the end. If
  the protein up to it matches 80% of any distinct model among the locus's tblastn hits (`_hit_models`,
  the top 20, as for the length check), the gene ends there; if not, the stop interrupts the gene (a
  pseudogene), and no later stop is tried. Until #301 it was compared with every model of the locus, and
  some are only parts of the protein (441 of 12,102 are under 80% of their gene's median length): UL97
  cut in half was valid. The 80% counts matching residues, not length: `merlinVar`'s US7 has 187 of 225
  residues, but 179 match (79.6%), so it is a pseudogene. `_cut_exons` shortens the exons, the
  same way for both strands, to the bases the CDS keeps. Both passes use the two functions, and write a
  line giving the shortened and the picked model's lengths, whether the gene is cut or interrupted, also
  when the refinement writes only its outcome. Before, there were three copies: on the minus strand each reused the stop's
  position as its exon counter, leaving a gene 4 bases long with the CDS `ATG`, and on the plus strand
  the end could be a base or more out in a spliced gene. Exons in `_annotate_locus` don't include the
  stop codon.
  **Where a gene ends** (#324): `_write_gene` writes every gene, of either pass, to both files from its exons
  and whether a stop codon was found: the GFF's positions and the CDS record cover the same bases, ending with
  the stop, or where the alignment ends if none was found. A protein without a final `*` so has no known stop.
  There were ten copies of this: pseudogenes' positions lacked the stop, the CDS file lacked any stop that
  had to be searched for, and with none found it had the 3 bases after the alignment. At the genome's edge
  those positions were outside the genome, which failed it.
  **Exon order** (#342): both passes read exonerate's exons with `_exonerate_exons`, as whole numbers sorted by
  start. They were sorted by their end as text, so a spliced gene with exons either side of 10,000 or
  100,000 was joined in the wrong order. No gene in Merlin does that, but a genome that starts elsewhere can.
  **What the summary reports** (#302): `_check_cds`, shared by both passes, gives each gene's kind
  (`PSEUDOGENE`, `SHORTENED` or none; the refinement adds `INCOMPLETE`), and `_annotate_locus` adds the
  locus to `found` under the kind of the model it writes. `_record_genes` makes one warning for each kind
  (`3 pseudogenes: RL1, UL111A, UL9`), after the missing genes and before the frameshifts. They point to
  `_annotationWarnings.txt` (`SampleContext.details`), not the log. A pseudogene's outcome line is `Gene
  UL128 is a pseudogene!`; it was "A valid ORF has been found", and the summary reported only missing genes
  and frameshifts.
- **proteins** (`_proteins`, `_refine_gff`): translates the CDSs that aren't pseudogenes (#302: the check
  looked for `pseudo`, the name lines say `Pseudo`), then rewrites the GFF with one gene
  and mRNA line per locus spanning its exons.
- **lncRNA** (`_lncrna`): annotates long non-coding RNAs (`lncRNA_annotation.py` vs `lncRNAs.fasta`),
  written in `_cds.fasta` as the RNA reads, on either strand. One with no match, or with 80% or less of it
  in its longest match, is left out: the script lists it with the reason in `<out>_lncrna_left_out.txt`,
  and `_lncrna` reports it in the warnings file and, after every other phrase, in the batch summary (#304).
- Produces GFF3 annotation file formatted for ENA submission

**Inputs:** Assembled FASTA genome  
**Outputs:** per genome, in the batch folder: `<genome>_annotation.gff`, `_cds.fasta`,
`_proteins.fasta`, `_annotationWarnings.txt`, plus `_logFile.txt`, `_tools.log` and the batch's
`batch_summary.txt`; a failed genome gets `<genome>_FAILED`.

---

### Module 6 — Database Submission (`dbsubmission/`)

**Entry:** `dbsubmissionQt.py` (the window) → `utils/dbsubmissionpipeline.py`'s `submit_batch()`, which
runs without a window (#137, ADR-0007's shape). The window pairs the selected gzipped FASTQs and builds
the run settings (the three Yes/No choices, the three tables, the Webin username and password, which is
a `repr=False` field and never logged, the batch folder and the reads' folder); `check_inputs()` holds
nine checks. Since #163 the batch folder is the window's **Output folder** (a blank entry is no
folder, as #150), which `submit_batch()` makes; a folder that already holds a submission's records
(`accessionNumbersTable.txt`, or a file with `Receipt` in its name) is refused, as a re-run would
overwrite them. webin-cli reads the FASTQs from the reads' folder (`-inputDir`); before, they were
symlinked into the batch folder. The reads' folder is the first pair's (one file dialog picks from one
folder; #165). After registering a new sample the pipeline still pauses 3 s, in case ENA needs time
before webin-cli checks the manifest's `SAMPLE`: unconfirmed, and the smoke tests can't tell (#165). A failure before any sample (the template, or the new project) raises
`SubmissionStopped`, which the window shows as its "ENA submission stopped" dialog. The accession
dictionaries are fresh each run. Since #142 the window runs the batch on a worker thread
(`utils/qtbatch.py`, as assembly's does since #126), so it stays responsive. A `SubmissionStopped` comes
back from the worker as a result, so it still gets the Warning, not the crash report. The window shows
the run's password as `<hidden>` in a stop or crash report. Its close refusal adds that anything sent
to ENA stays there, and that `accessionNumbersTable.txt` lists the accessions so far (#173: the table
is rewritten whole, through a `.tmp` and `os.replace`, after each sample's registration or reads-table
accession and when each sample ends, so a Ctrl-C or kill leaves the last complete table; a new
project's accession is in `projectReceipt`). Before #173 the table was written only after the last
sample. The three tables are read by one function, `_read_table()` (#348): as a spreadsheet saves
tab-delimited text (`csv`'s `excel-tab`: a quoted cell reads as typed), a line break or tab inside a cell
made one space, in UTF-8 or else Windows-1252 (Excel's); the first line skipped and reading stopped at the
first blank row, as before. `check_inputs()`'s last check is the tables themselves (#351,
`_table_problems()`), on the rows the batch will use: the project table's first row with a new project,
and each selected sample's rows (others are ignored). Each sample must have exactly one reads-table row,
and one sample-table row with new samples (two rows submitted its reads twice); each row its columns
(4, 15, 10; an extra one only if empty; a too-short row gets no other check, as its cells may be out of
place); the required cells filled (the reads table's accessions not when GRACy creates them); and both
FASTQs a reads-table row names in the reads' folder. Before #351 a sample with no reads-table row was
registered at ENA, then failed. With new samples, each selected sample's row is also checked
against ENA's default checklist (ERC000011), copied into `dbsubmission/utils/enachecklist.py` from the
checklist itself (#349): the collection date (column 15, sent as `collection date`) against its pattern,
the country (column 6) against its list, exactly. Every problem in the tables is listed in one Problem,
"The tables need fixing: nothing was sent.", one line each naming the table, the row and the sample, so
the window's one dialog shows them all; a spreadsheet's `15/03/2019` is refused, not converted. Every value written into `project.xml` and `<sample>_sample.xml` goes
through `_xml()`, which writes `&`, `<`, `>` and both quotes as entities; ordinary tables give the same
bytes as before. The smoke
harness calls `submit_batch()` directly, or through the window with `--via-window`; `--awkward-tables`
runs it on tables saved as Excel saves them, with those characters, accents and a line break;
`--bad-tables` runs bad tables through the window, which must list every problem and send nothing. The
failing sample's FASTQs are empty, so the tables check passes them and webin-cli rejects them (#351). (Helpers:
`dbsubmission/utils/enasubmit.py`; that folder also holds the `submission.xml` template and
`webin-cli-4.2.0.jar`.) *(Corrected 2026-12-05: this section described a `dbsubmission.py`
that packages genomes; no such file exists.)*

**What it does:** submits **raw reads** to ENA. Optionally registers a new project (`project.xml`, by
`curl` to the drop box) and new samples (`<sample>_sample.xml`), then submits each sample's reads with
webin-cli (`<sample>_manifestFile.txt`). "Test submission" = Yes uses ENA's test server
(`wwwdev.ebi.ac.uk`, webin `-test`), whose submissions are discarded within 24 hours.

**Inputs:** paired gzipped FASTQs; project, sample (15 columns, the 15th the collection date since #349) and reads (10 columns) tables; Webin
username and password  
**Outputs (the batch folder, the output folder the user chose, #163; before, the folder GRACy was started
from):** XMLs, receipts (`projectReceipt`, and per sample `<sample>_sampleReceipt.txt` and
`<sample>_fastqReceipt.txt`; before #163 the last two were one file each, which kept only the last
sample's), manifests, `accessionNumbersTable.txt`, plus the runner's per-sample logs, `<sample>_FAILED` markers and `batch_summary.txt` (#50). Guarded by the #70 smoke
test, which never contacts ENA.

---

## Data Flow Diagram

```
Raw FASTQ reads (R1, R2)
        │
        ▼
[1] Reads Filtering ──────────────────────── trim-galore, fastuniq
        │ filtered FASTQ
        ▼
[2] Assembly ─────────────────────────────── SPAdes, Bowtie2/BWA, Lofreq/VarScan
        │ scaffolds.fasta + BAM + VCF
        ├──────────────────────────────────→ [3] Genotyping (reads in → ID cards)
        │                                        jellyfish + kmerDB
        ├──────────────────────────────────→ [4] SNP Calling (FASTQ + FASTA + GFF + CDS → VCF, effects, BAM)
        │                                        Bowtie2, Lofreq/VarScan, Matplotlib
        ├──────────────────────────────────→ [5] Annotation (FASTA → GFF3)
        │                                        BLAST + proteinDB
        ▼
[6] DB Submission ──────────────────────── (FASTA + GFF3 + metadata → ENA package)
```

Modules 3–5 can run in any order after Module 2 completes. All inter-module communication is via files.

---

## Key Patterns & Conventions

### GUI Pattern (every module)

*(Updated 2026-12-06.)* Each module is a Qt Designer-style class with absolute widget positions
(`setGeometry`, no layouts):

```python
# src/scripts/<module>/<module>Qt.py
class Ui_Form(object):
    def setupUi(self, Form, installationDirectory):
        # Every widget at fixed pixels; buttons connected to methods below
        self.runButton.clicked.connect(self.performAssembly)

    def performAssembly(self):
        # Builds RunSettings from the widgets and shows check_inputs()' first problem, if any.
        # Then calls the headless pipeline (utils/<module>pipeline.py, ADR-0007), e.g.
        # assemblypipeline.assemble_batch(), whose samples each run through the command runner
        # (toolrunner.py) with one try/except per sample (batch.py), and shows the summary dialog.
        # Every window runs that call on a qtbatch.Batch worker thread (#126, #138-#142).
        ...

if __name__ == "__main__":
    uiscale.apply_qt_scaling()          # #108: before the QApplication
    app = QtWidgets.QApplication(sys.argv)
    ...
```

**Every module's pipeline runs without its window.** Assembly's moved to `utils/assemblypipeline.py`
in #14 ([ADR-0007](../decisions/ADR-0007-headless-assembly-pipeline.md)), and reads filtering,
genotyping, SNP calling, annotation and ENA submission followed in #133–#137, each to its own
`utils/<module>pipeline.py` in ADR-0007's shape. Each window is a thin layer: it builds the run
settings, shows the first input problem, and shows what the pipeline logs and reports.
**Responsiveness:** every module window runs its batch on a worker thread (`utils/qtbatch.py`):
assembly's since #126, the others since #138–#142. They repaint and answer while it runs, genotyping's
since #175 too (it stalled during its k-mer loading). Closing is refused mid-batch (`guard_close`,
whose message a window can extend, as ENA submission's does), and Ctrl-C in the terminal ends it. The launcher (`src/.GRACy_main.py`) is Tkinter (`Toplevel1`).

**One sample, the same code path (#234).** Each pipeline's batch loop body is its `<x>_one` (`filter_one`,
`assemble_one`, `genotype_one`, `annotate_one`, `call_snps_one`). It runs one sample and returns its
`batch.SampleResult`: a failure gets its `FAILED` marker and a log line, and doesn't raise. Each
`*_batch` calls it, and so does `utils/fullpipeline.py`'s `run_all`. That runs a reads folder through
all five stages, sample by sample, each stage in its own folder in the output folder. Every path option
is made absolute on entry (#354), because each stage works in its own folder. Every input is
checked first (`check_inputs`). A failure skips only the stages that need it (`NEEDS`). A sample that reads
filtering left with nothing to work on (no HCMV reads, or no reads) skips the rest, which doesn't count
against the exit code (#289).
Each finished stage is added to the **run record** (`run_state.jsonl`, `utils/runrecord.py`), and
`run_summary.tsv` is rewritten from it, and so is `run_table.tsv` (#425): a row per sample, a column per
stage, with key figures that `utils/runfigures.py` reads from the stages' own files. `--resume` (#236,
[ADR-0011](../decisions/ADR-0011-resume-from-a-run-record.md)) keeps the stages recorded as finished and
runs the rest in two passes: the stages that never finished, then those that failed and the ones waiting for
them. Just before a stage runs again, the earlier attempt's files are deleted by name (`stage_files`: **a
stage that starts to write a new file beside other samples' adds it there**). One run at a time holds the
folder's lock (`utils/runlock.py`). Each stage takes the previous one's outputs from
the `Sample` it is handed (`STAGE_FUNCTIONS`). SNP calling has a batch folder per sample, because each
sample is its own reference. `src/scripts/run_pipeline.py` is the command line over it; there's no
window (manual chapter 11). Reads filtering's `summaryTable.txt` is written by
`write_summary_table`, from each sample's statistics.

### External Tool Invocation

*(Updated 2026-12-05.)* Originally every tool was called with `os.system("toolname arg1 arg2 ...")`:
return codes ignored, user input concatenated into shell strings. Since #12 and #42–#50, every module
calls tools through `toolrunner.py` (argument lists, no shell, a failing tool raises; see Shared
Utilities), and since #16 the launcher starts modules the same way. No `os.system` call remains in
`src/`. The tool's conda env comes from the runner's table, under `installDir`.

**Java tools (#356).** The runner starts picard's and varscan's jars itself, with the env's `java`
(`JARS`: the jar found by pattern under `share/`, the wrapper's memory defaults unless the call gives
`-Xm…`), not through bioconda's wrappers. Those export `LC_ALL=en_US.UTF-8`, and where that locale isn't
installed Java reads every file name as ASCII, so a path with `é` in it isn't found; they also prefer
`$JAVA_HOME`'s Java. Every Java tool (picard, varscan, `java` for webin-cli) runs with `LC_ALL` set to a
UTF-8 locale that exists here (`utf8_locale`: `C.UTF-8`, else `en_US.UTF-8`, else any, from `locale -a`,
found once per run). Other tools keep the user's locale. With no UTF-8 locale, Java tools keep the user's,
and the sample's `tools.log` says so once.

### Configuration Parsing

Assembly config files are `Key value` lines (tab or spaces between key and value), `#` comment lines
and blank lines. Since #15 they're read **by key** by `src/scripts/utils/assemblyconf.py` into a frozen
`AssemblyConfig` (switches as bools, read paths absolute, `None` for "not given" or a trim set to `no`).
`performAssembly` calls `load_all()` on every selected conf **before any sample runs**: any problem in
any file (missing/unknown/duplicate key, bad value, read file that doesn't exist), or a `Project_name`
used by two confs (each sample's folder is named after it; #110), is reported in one dialog and
nothing runs. Each sample then runs from its `AssemblyConfig` alone, in the headless pipeline (#14),
which also copies the conf (`source_path`) into the sample folder. Relative read paths
resolve against the conf's own folder. The filter settings are required only with
`Reads_quality_filter yes`, the `_toFill` pair (both or neither) only with `Refine_assembly yes`; the
full rules are on #15. Stage 1 passes the config to `utils/qualityfilter.py`'s `quality_filter()`
in-process (#106; it replaced `runQualityFiltering.py` and the `qualityFiltering.conf` it read by
position). Example: `data/assembly.conf`.

A batch's confs can be created from read files (#191): `assemblyconf.plan_confs()` pairs the assembly
reads (`readpairs.pair_reads`), names each sample after its prefix without reads filtering codes,
matches the fill reads by stem (equal, or one is the other plus `_something`; the longest shared stem
wins, then an exact match; a tie or no match is a problem), or defaults them (the `_dd` pair's sibling,
else the assembly reads, or none with `Refine_assembly no`), and checks the **template conf** with
`load()` on placeholder reads. `confs_from_reads()` writes `<out>/<name>.conf` only if there is no
problem, never over an existing file. The assembly window's "Create samples from reads…" dialog
(`CreateSamplesDialog`, a preview and the problems) and `src/scripts/assembly/make_confs.py` are thin
layers over them.

### Shared Utilities

`src/scripts/utils/biomodule.py` provides:
- `reverseComplement(seq)` — BioPython-based reverse complement
- `ambiguityCode(bases)` — IUPAC ambiguity code lookup

`src/scripts/utils/toolrunner.py` (#12, [ADR-0004](../decisions/ADR-0004-command-runner.md)) runs
bundled tools without a shell and raises `ToolError` on a non-zero exit: `ToolRunner.run()`,
`run_pipeline()` (checks every stage of a pipe), a tool→conda-env table, `SampleLog` (one line per
run in `logFile.log`, full output in `tools.log`) and `remove_files()` (`rm -f`). `batch.py` holds
the per-sample failover pieces: the `FAILED` marker and `batch_summary.txt`. The summary also lists
samples that completed with **warnings** (#123), which a module adds to the sample's context as it
writes them to the sample's log (in assembly: gaps left open, missing or unchecked ends, low-coverage stretches,
intermediate files not all removed);
the end-of-batch dialog shows the Warning icon for them too. Migrated: **the whole
assembly module** (all six stages and their helpers; guarded by `tests/test_assembly_migrated_stages.py`),
**genotyping** (#47; guarded by `tests/test_genotyping_runner.py`), **annotation** with its
`lncRNA_annotation.py` helper (#49; `tests/test_annotation_runner.py`), **reads filtering** (#46;
`tests/test_readsfiltering_runner.py`) and **SNP calling** with `trimPolyN.py` (#48; replaced by the in-process `polytails.py` in #337;
`tests/test_snpcalling_runner.py`), and **ENA submission** (#50; `tests/test_dbsubmission_runner.py`;
the password is a runner `secret`, shown as `<hidden>` in every log and error). These five write every
sample's files into one folder (ENA submission: the working folder), so there the marker is
`<sample>_FAILED` (genotyping: `<sample>_1_FAILED`), the logs are `<sample>_logFile.txt` + `<sample>_tools.log`, `batch_summary.txt`
goes in that folder, and a failed sample gets no result files there (reads filtering also
leaves it out of `summaryTable.txt`). `shellfree.py` replaces the `| awk` mean depth and `| wc -l`
stages of old pipes with values identical to what the modules read back. `textsort.py` replaces
`sort -kNrn,Nrn` exactly (ties by the locale's collation, as GNU sort): annotation picks each locus's
model from the first sorted tblastn hit. `alignment.py` (#13) is the shared paired-end chain (`bowtie2_index()`; `align_pe()`: bowtie2 → `samtools view -bS -h` →
`samtools sort`, returning `<prefix>_sorted.bam`) used at five sites. `launcher.py` (#16) starts the modules from the launcher
(`src/.GRACy_main.py`) without a shell, reports a launch that can't start, and reaps closed modules;
its `layout(factor)` is the launcher window's design, scaled (#108). `uiscale.py` (#108) picks the
display scale factor and sets Qt's scaling before a module's `QApplication` (see Application Startup).
`fastqcheck.py` (#86, [ADR-0006](../decisions/ADR-0006-fastq-input-check.md)) checks each sample's
input FASTQ pair before any tool reads it, in every reads module (assembly, genotyping, reads
filtering, SNP calling; stage `input check`). It's always on: it rejects compressed input, incomplete
or malformed records, a file with no reads (#289) and mates with different record counts, and ignores trailing blank lines.
`genomeends.py` (#116) checks the genome stage 6 delivers for a **missing end** or an **overlong end**
(#422). HCMV's ends are
repeats, so it doesn't place them on Merlin directly: it matches unique 500 bp Merlin anchors, reaching
10 kb inwards from each terminal repeat (TRL 1–1,324, TRS 233,109–235,646), with blastn (≥ 85%
identity over ≥ 400 bp). The outermost anchor found gives the shortfall against Merlin. Over 1,000 bp
is a missing end; under −1,000 an overlong end, whose log line names the likely repeat (*c* before the 5'
*a*, *b* after the 3' *a*) up to 3 kb and a different arrangement beyond (calibrated on the 320 published
genomes: natural ones are within about 700 bp at either end). When no anchor within 10 kb matches an end, it looks in to 50 kb, on both strands
(#309), and takes the outermost match: forward and over 1,000 bp short is a missing end; forward and about
the expected length (or over 1,000 bp longer, which that far in can't be called overlong), reverse, or none at all are "could not check", each with its own reason in the log
(both strands, because a forward-only search that deep gave false losses of 28–41 kb in genomes with a
flipped segment). Its own WARNING block goes to `logFile.log`,
apart from the gap warning. It's best effort: a check that can't run reports "could not check" and
never fails the sample. The grill decisions and the 320-strain calibration are on #116 and #309.
`duplicatedregions.py` (#282) then looks for a **duplicated region** in the same genome, in two ways.
Against Merlin: blastn hits (≥ 500 bp, ≥ 80% identity) in the same direction that share Merlin but not
genome bases, 1,000 bp or more of Merlin in all, outside its repeats. By genotype: one of the 13
hypervariable genes in two places at least 500 bp apart, each with at least half of a genotype's k-mers
(the bundled filtered database, all stored in Merlin's direction). Both are needed: variable genes such as
RL12 are often too unlike Merlin to align, and not every region has one of the 13 genes. Of 320 published
genomes it flags one (KX101024, 1.2 kb). Of 127 simulated second copies of a gene it finds 121 (the Merlin
check alone, 14); the rest are short genes whose copies are closer than 500 bp. Best effort, like the
missing-end check. The duplication comes from stage 3, which isn't changed: choosing one piece would mean
choosing a strain at each place.
`lowcoverage.py` (#297) last lists the genome's **low-coverage stretches** (fewer than 10 reads) in
`<name>_lowCoverage.bed` (name, start, end, lowest depth) and writes `<name>_genome_masked.fasta`, the same
length with them as `N`. Both go in the batch folder for every sample, even with nothing listed; the genome
itself is unchanged, and is still what annotation and SNP calling use. It aligns the cleaned assembly reads
to the delivered genome (bowtie2, duplicates left out with picard, `samtools depth`), and the fill reads only
if that leaves something thin, since stage 5 may have closed a gap with them. Each base gets the higher of
the two depths, not the sum: by default the fill reads are the assembly reads before deduplication. A
stretch under 100 bp at either end isn't listed, as reads always run out there. Best effort: if it can't run,
the warning is "low coverage not checked" and neither file is left.

**Threads and memory** (#298, [ADR-0010](../decisions/ADR-0010-assembly-memory-is-a-limit.md)): the threads
setting reaches every assembly step that takes one; `test_assembly_limits.py` fails if a fixed count comes
back. The memory setting is a limit. `assemblylimits.py` turns the two into SPAdes' `-t` and `-m` (at most 4
threads per GB, or the threads' buffers don't fit) and `normalize-by-median.py`'s `-M` (at most 4 GB, all of
which it reserves). The aligners, BLAST, picard and jellyfish aren't limited; jellyfish starts at 10 million
entries and doubles as needed. Stage 1's `mergeQualFilteredMates.py` re-pairs the filtered reads holding only
the second file's read names and positions (#323; 0.2 GB for 1.4 million pairs, where holding the reads took
8.9 GB), so normalisation is the peak, at 4.1 GB. Stage 2 needs only one of its ten SPAdes runs to work, so `getBestAssembly.py`
lists those that fail in `spadesFailures.txt`, and the pipeline turns that into a **warning** and log lines.
SPAdes says that it ran out of memory in its `spades.log`, not on stderr, so that is where it is looked for.

`assemblypipeline.py` (#14, [ADR-0007](../decisions/ADR-0007-headless-assembly-pipeline.md)) is the
assembly pipeline, with no Qt: `assemble_batch(configs, settings, log=print, on_sample=None)` runs a
batch and returns a `batch.SampleResult` per sample, and `assemble_sample()` runs one and raises if it
fails. `RunSettings` holds the **run settings** (threads, memory, keep intermediate files) plus the
installation directory and the **batch folder**. `SampleResult.genome` is the genome the run delivered
(`None` with stage 6 off). The six stages were moved from the window as they were, one function each
(tidy-ups: #127, #128, #129); they still move between the stage folders with relative `os.chdir`s, and
both functions give the caller's working directory back. Its tests run in CI
(`tests/test_assemblypipeline.py`). With `keep_intermediate` false (the window's "Leave intermediate
files: No", the default), a sample that completes has its **intermediate files** removed by
`intermediates.py` (#129): everything in the six stage folders except `KEEP`, its keep-list (each
stage's hand-off, the statistics, histogram and open-gap list a user reads, and stage 6's BAM and
VCF), with a line in `logFile.log` saying how much went. It's the only place the setting is read;
stage 3's own pattern clean-up was removed. A failed sample keeps everything. It's best effort, as
the genome is already delivered: a file that can't be removed stops the clean-up and gives a
**warning** (`logFile.log` and the batch summary), never a failure.

**Awkward paths** (#284): input files can be anywhere and called anything; the output folder needs a path
the tools can handle. Assembly links the conf's reads into the sample folder's `readLinks/` under plain
names (`_link_reads`) and every stage uses the links, since prinseq passes its input's path to `sh`;
`logFile.log` shows the reads' own paths, and the links go with the intermediate files. With filtering
off, `1_cleanReads/` links to the reads themselves, as it outlives `readLinks/`. The tools work from the
output folder's *real* path, which nothing can hide from them, so `pathcheck.folder_problem()` refuses an
awkward one before anything runs: in `assemble_batch`, `plan_confs` (the dialog and `make_confs.py`),
annotation's `check_inputs`, `fullpipeline.check_inputs` and the assembly window. Each module has its own
list (`ASSEMBLY`, `ANNOTATION`), so nothing that works is refused; `tests/test_path_characters.py` checks
both lists against the real tools. A `Project_name` names a folder, so assembly's list applies to it
too (`assemblyconf.name_problem`).

All other utilities in module-level `utils/` subdirectories are standalone scripts called with `sys.argv` arguments: run through the command runner (`runner.run("python3", script, …)`), not imported as Python modules. Exception: `dbsubmission/utils/enasubmit.py`, imported by the ENA submission module (#50).

---

## Installation & Runtime Environment

**Installation (`install.sh`):**
1. Rewrites the shebang line of `GRACy.py` to point to the app env's Python (`src/condaApp`). On a fresh
   install (no Miniforge yet) it first checks that `df` shows `NEEDED_GB` free (9: a fresh install's
   measured peak, 8.6 GB, rounded up; 7.1 GB once the downloads are deleted) and stops before downloading
   anything if not (#398). A re-run doesn't check, and a quota isn't visible to `df`.
2. Installs Miniforge (a pinned release, conda-forge only) in `src/miniforge` if absent (ADR-0008)
3. Creates each missing env from its explicit lock, `envs/<env>.lock` (every build, nothing solved),
   with conda run under a scratch `HOME` so no user config adds a channel; it never writes conda
   config. An existing env whose packages differ from its lock (`conda list --explicit --md5`) is
   rebuilt from it: moved aside to `<env>.old`, created at its real path, and put back if that fails;
   a leftover `<env>.old` from an interrupted run is restored first (#231, replacing #195's `conda
   install --file`, which never removed what a lock dropped). Re-running adds any missing env. A new
   env is checked as strictly as a rebuilt one: it must match its lock, not only have its main program.
   An env that fails is deleted and tried once more, then the run carries on with the others (#283).
   conda's output is kept in memory as well as logged, as a full disk can't take the log either, and
   each failed try shows its last lines on the terminal with a plain sentence for two causes it
   recognises (#398): a full disk or quota (`Disk quota exceeded`, `No space left on device`), which isn't
   retried and stops the run, and no network (`CondaHTTPError`, `ProxyError` and the like), which stops
   the run if the retry fails the same way. The envs left are listed as `not tried (…)`, so a re-run
   picks them up. A disk-full failure leaves nothing to clear: on a filled 3 GB disk, the re-run
   elsewhere with room completed and every tool ran (conda downloads a broken archive again).
4. Applies the one-line lofreq patch to `src/condaLofreq` (ADR-0005, #198)
5. Notes an old `src/conda` (Miniconda, before #193) or `src/conda2` as unused, and a `~/.condarc` that
   lists `defaults` (#226)
6. Ends with `GRACy is installed: every environment is up to date.` and exit 0, only if every env matches
   its lock and lofreq is patched, after deleting conda's downloaded package files (`conda clean
   --tarballs`, about 1.5 GB; the unpacked copies share their files with the envs through hard links, so
   they stay, #398). Not when `CONDA_PKGS_DIRS` points conda at a cache of the user's own, such as CI's,
   which keeps its downloads between runs. Otherwise the last lines say the installation is INCOMPLETE and name each part
   that failed, and it exits 1 (#283). A failed Miniforge stops the run there, the same way; its
   installer is downloaded under a temporary name (`.part`), and a failed install deletes it, so the
   next run never reuses a broken one.

**Conda environments** (each tool's env is one entry in `src/scripts/utils/toolrunner.py`'s table):
- `src/condaApp` (Python 3.12, PyQt5 5.15, Biopython 1.88 since #225; ADR-0008): GRACy's own Python, the `python3`
  that runs `GRACy.py`, every module and every helper script. Nothing else.
- `src/condaCurrent` (Python 3.11; ADR-0008): each tool once its upgrade passed #61's bar, pinned
  exactly: samtools 1.25 (#194; its `mpileup` passes `-d 8000` explicitly since #208, which raised 1.3.1's
  250 cap and logs where coverage reaches it), bwa
  0.7.19 and bowtie2 2.5.5 (#195; `bowtie2-build` is run by this env's Python). Its perl (5.32.1, #200) runs
  every Perl script: this env's bin is first on PATH, so `#!/usr/bin/env perl` tools (prinseq)
  run on it too. GapFiller is given the bwa to run (`-B`), and writes its output in
  capitals (#303; it left the bases of an overlap it joined in lowercase).
  #196 added tabix and bgzip (htslib 1.25's), picard 3.5.0 with r-base (the insert-size
  histogram), varscan 2.4.6, and `java` (openjdk 21), which runs picard's and varscan's jars (started by the
  runner, not their wrappers: #356) and ENA submission's webin-cli 4.2.0. Assembly reads picard's mean insert
  size by column name (`assemblypipeline.insert_size`), not by line and column. #197 added bcftools
  1.25 (assembly's consensus, given its reference with `-f` and `-s -` so every ALT applies, never an IUPAC code), which pinned r-base at 4.2.3 and
  openjdk at 21.0.8: bcftools' only htslib-1.25 build needs gsl 2.6, and those are the versions that
  share it. #199 moved exonerate 2.4.0, cd-hit 4.8.1 and cap3 unchanged (their last releases) and
  added lastz 1.04.60 and blast 2.17.0 (blastn, tblastn, makeblastdb; `makeblastdb` builds v5
  databases); blat, never called, is gone. #200 moved perl, curl (ENA submission's uploads), khmer,
  prinseq, fastuniq and fastx_toolkit unchanged, and added trim-galore 0.6.11 with cutadapt 5.2,
  seqtk 1.5 and jellyfish 2.3.1 (`kmer-jellyfish`).
  bam2fastq is gone: `bamfastq.bam_to_fastq` writes a BAM's read pairs with `samtools collate` and
  `samtools fastq`. #215 replaced trim-galore 0.6.11 by 2.7.0, the Rust rewrite: one binary, so cutadapt
  (and fastqc) left the env, and the calls take `--paired` and no `--path_to_cutadapt`. They also take
  `--no_poly_g`: 2.x's poly-G auto-detection (on when 0.02% of the first million reads end in G) switched on
  for a 4-colour MiSeq sample and cut real G runs, changing its SNP calls; with it off, 2.7.0's output was
  identical to 0.6.11's. SNP calling cuts poly-G/C tails itself (`polytails.py`).
- `src/condaTools` (Python 3.7): only bedtools 2.29.2, held (#199, #200): from 2.30 its `bamtofastq`
  writes each read twice, and 2.29.2 can't share `condaCurrent`'s xz, so this env stays until a
  bedtools release carries the fix. An existing install's old copies of moved tools are removed
  when `install.sh` rebuilds it to its lock (#231).
- `src/condaSpades`: SPAdes 4.2.0 (ADR-0002)
- `src/condaLofreq` (Python 3.11): lofreq 2.1.5 with htslib 1.24 (#198). Every bioconda build of 2.1.5
  pins htslib <1.25, so it can't share `condaCurrent`'s; it moves there once a build against 1.25
  exists. Not on GRACy's PATH: lofreq puts its own bin first when it starts its call-parallel wrapper,
  so the wrapper's bare `lofreq`, `bcftools` and `python` are this env's.
- `src/condaLegacy` (Python 3.6): the tools that used to need Python 2, frozen at their last release
  (ADR-0005): ragout and mummer, for good (#198; bcftools moved to `condaCurrent`, #197, and lofreq to
  `condaLofreq`, #198). It replaced `src/conda2` (Python 2.7), which older installs may still have, unused.
- `src/condaDocs`: pandoc and typst, for building the user manual's PDF (ADR-0009). Not installed by
  `install.sh` and not on GRACy's PATH: `docs/manual/build.sh` creates it from `envs/docs.lock` the
  first time it runs.
- `src/conda` (Miniconda, Python 3.7; ADR-0001, superseded): older installs still have it, unused.
- Each env is `envs/<env>.yml` (exact versions) plus `envs/<env>.lock` (every build), regenerated with
  `envs/lock.sh` (a fresh solve; `--add <env> spec…` / `--remove <env> name…` change only those
  packages, #195). PATH (`toolpath`) gets `condaCurrent`, then `condaTools`, then `condaLegacy` (#194).

**Runtime:**
```bash
./GRACy.py                     # Tkinter main window (GRACY_SCALE=1.5 ./GRACy.py to set the scale, #108)
# Each module button spawns:
python <installDir>/src/scripts/<module>/<module>Qt.py <installDir>
```

---

## Reference Data

| Location | Contents | Used By |
|----------|---------|---------|
| `data/merlinReference/hcmv_genome.fasta` | HCMV Merlin reference genome | Assembly (scaffolding) |
| `data/merlinReference/*.bt2` | Bowtie2 index | Assembly |
| `data/merlinReference/hcmv_genome.fasta.*` | BLAST index | Assembly |
| `data/merlinReference/merlinGenome_*.txt` | Segment annotations | Assembly, Annotation |
| `src/scripts/annotation/proteinDB/` | BLAST DBs for ~20 HCMV proteins | Annotation |
| `src/scripts/genotyping/kmerDB/` | K-mer databases for strain ID | Genotyping |
| `src/scripts/genotyping/fastaFiles/` | Reference sequences per species | Genotyping |

---

## Known Issues & Technical Debt

> **The prioritised, verified action plan lives in [`improvement-plan.md`](./improvement-plan.md)**
> (impact × risk, ranked, with a recommended sequence). The table below is the raw register;
> the plan is what to act on. Originally verified against source 2026-07-09; **status column updated 2026-12-06**.

| Issue | Location | Severity | Status (2026-12-06) |
|-------|---------|---------|---------|
| Return codes from `os.system()` calls silently ignored → **silent wrong science** | was 858 calls, all modules | High | **Fixed** (#12, #42–#45, #46–#50: every call via `toolrunner.py`, fails loudly; the launcher via `launcher.py`, #16) |
| Command injection: user args concatenated raw into shell strings | All `*Qt.py` | High | **Fixed**: every module and the launcher are shell-free (argument lists only, ADR-0004; #12, #42–#50, #16) |
| Pipeline logic is a side-effect blob inside the Qt class — untestable, not headless | All `*Qt.py` | High | **Fixed for assembly** (#14, ADR-0007: `utils/assemblypipeline.py`, tested in CI), reads filtering (#133), genotyping (#134), SNP calling (#135), annotation (#136) and ENA submission (#137): every module's pipeline now runs without its window |
| Module windows freeze while a batch runs (no repaint, no answer to the window manager) | All `*Qt.py` | Medium | **Fixed** for assembly (#126), reads filtering (#138), genotyping (#139; its k-mer loading stalls fixed by #175), SNP calling (#140), annotation (#141) and ENA submission (#142): every window runs its batch on a `qtbatch` worker thread |
| A module's scratch folder is the folder GRACy was started from, where it deletes or moves the user's files | reads filtering, genotyping, annotation | High | **Fixed** for reads filtering (#144: a fresh scratch folder per batch, `utils/scratchfolder.py`), genotyping (#152, which deleted `*.jf`) and annotation (#160, which moved `<genome>*`, the input genome included) |
| ~~Dead non-Qt twins + `.bak`/`._` copies~~ | `src/scripts/*` | — | Done (#7; the last two dead assembly helpers, `completeGenome.py` and `joinScaffolds_trivial.py`, deleted in #60) |
| ~~No shared command-runner~~ | Throughout | — | Done: `toolrunner.py` (#12, ADR-0004) |
| Alignment chain (bowtie2/bwa/samtools) re-typed at many sites, no shared module | Throughout | Medium | **Done for the plain chain** (#13): `utils/alignment.py` serves assembly `bowtiePE()`, SNP calling, reads filtering's Merlin statistics, genotyping and `gapPrediction.py`. Sites that deliberately differ (host removal, `joinScaffolds*.py`, `createCenterScaffold.py`, bwa in `bwaPE()`) keep their own calls |
| ~~Positional, schema-less config parsing~~ | `assembly.conf` handling | — | **Fixed** (#15): read by key and checked before any sample runs (`utils/assemblyconf.py`); the generated `qualityFiltering.conf` hand-off was removed in #106 (`utils/qualityfilter.py`) |
| ~~Python 2 EOL conda env~~ | `install.sh` | — | Done: replaced by `condaLegacy` (#17, ADR-0005). Python 3.6/3.7 themselves EOL → #61 |
| Repo bloat — `.git` is ~335 MB | git history | Low | Installers/jars untracked (#8); still in **history** (purging needs a force-push; optional) |
| ~~Committed `GRACy.py` build artifact~~ | `GRACy.py` | — | Done: gitignored, generated by `install.sh` (#9) |
| ~~macOS `.DS_Store` / `._*` files committed~~ | Throughout | — | Done (#8) |
| ~~No test suite~~ | Repo root | — | Done: unittest suite in CI (#11; on the real envs, no unexpected skips, #238; smoke harnesses in CI on demand, `smoke.yml`) + two end-to-end goldens (Merlin, merlinVar), failover mode (`tests/README.md`) |
| ~~`>null` redirects write a literal file `null`~~ | Throughout | — | Done (#10) |
| prinseq exits 0 on bad input (truncated FASTQ silently loses reads) | stage 1, SNP calling | Medium | **Fixed** (#52: the runner treats prinseq's `ERROR:` stderr line as a failure, ADR-0004 addendum). A file cut at a line break is caught by the input FASTQ check (#86, ADR-0006) |
| ~~A genome missing sequence at an end is shorter, with no report~~ | assembly stages 2–3, 6 | — | **Fixed** (#116): stage 6 reports a **missing end** over 1,000 bp in `logFile.log` (`utils/genomeends.py`). Rebuilt from the fill reads when the assembly reads fail (#122); showing it in the batch summary → #123 |
| ~~Annotation writes BLAST databases beside the user's genome; every genome fails if that folder is read-only~~ | `utils/annotationpipeline.py` | — | **Fixed** (#160): every tool gets a copy in the scratch folder's `input/`; the smoke harness runs with the genomes' folder read-only |
| ~~Assembly fails on reads, and assembly and annotation in an output folder, with a space in the path~~ | `utils/assemblypipeline.py`, `utils/annotationpipeline.py` | — | **Fixed** (#284): reads are linked and genomes copied under plain names; an output folder the tools can't handle is refused before anything runs (`utils/pathcheck.py`) |
| ~~SNP calling writes `<reference>.fai` beside the user's reference; every sample fails if that folder is read-only~~ | `utils/snpcallingpipeline.py` | — | **Fixed** (#155): a copy in the sample's temp folder is indexed; the smoke harness runs with its inputs read-only |
| ~~SNP calling: lofreq `call-parallel` threshold depends on thread count~~ | `snpCallingQt.py` | — | Closed, not reproducible (#63; ADR-0005 addendum) |
| ~~GUI doesn't scale on high-DPI displays (tiny, or text cut off)~~ | all windows | — | **Fixed** (#108): one scale factor for every window (`uiscale.py`; override `GRACY_SCALE`) |
| Linux-only despite partial `sys.platform == "win32"` checks | Throughout | Low | Open (by design: Linux/HPC only) |

---

## Quick Reference: Entry Points per Task

| Task | File to edit |
|------|-------------|
| Change main window layout | `src/.GRACy_main.py` |
| Add a new pipeline module | `src/.GRACy_main.py` (button) + new `<module>/<module>Qt.py` |
| Fix assembly pipeline logic | `src/scripts/assembly/assembly.py` |
| Change scaffolding algorithm | `src/scripts/assembly/utils/scaffold_builder.py` |
| Add a new reference genome | `data/` (add FASTA + build Bowtie2/BLAST indices) |
| Change annotation proteins | `src/scripts/annotation/proteinDB/` |
| Update k-mer strain database | `src/scripts/genotyping/kmerDB/` |
| Change tool versions | `install.sh` (conda install pinned versions) |
| Fix SNP heatmap | `src/scripts/snpCalling/utils/plotHeatmap.py` |
