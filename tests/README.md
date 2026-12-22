# tests/

Lightweight regression tests for GRACy, using the stdlib `unittest` framework (no extra
dependencies). Tests that touch PyQt5 need the bundled Python environment and skip
themselves otherwise.

## Run

```bash
# From the repo root, using the bundled interpreter (has PyQt5, Biopython, etc.)
src/condaApp/bin/python -m unittest discover -s tests -v
```

Plain `python3 -m unittest discover -s tests` also works, but PyQt5-dependent tests will
be skipped unless PyQt5 is importable.

**CI** (#238) installs every env with `install.sh` and runs the suite as
`QT_QPA_PLATFORM=offscreen src/condaApp/bin/python tests/ci_run.py`: the same discovery, but any skip
not in `ci_run.py`'s `ALLOWED_SKIPS` (test id → why) fails the run, since with every env installed a
skip is a test that didn't run. A skip's reason names the env or tool it checks (guarded by
`test_ci_run.py`). The smoke harnesses run in CI too (`.github/workflows/smoke.yml`): on demand, on a
PR changing `envs/*.lock`, and on a PR labelled `smoke`.

## Layout — the home for scripts, sets, and outcomes

| Location | Holds | Tracked? |
|---|---|---|
| `tests/` | unittest regression tests, one per fix, each naming its issue in the docstring | yes |
| `tests/harness/` | reusable **verification scripts** too heavy for unittest (e.g. `verify_install.sh`, the full toolchain-install reproducer; `verify_toolchain.sh`, a seconds-long check that every tool in all three envs loads (guarded by `test_verify_toolchain.py`); `smoke_assembly.{sh,py}`, the #11 end-to-end pipeline run) | yes |
| `tests/fixtures/` | small committed **inputs** a test needs (e.g. `smoke_assembly.conf.template`) | yes |
| `tests/expected/` | **golden / known-good outputs** to diff against (e.g. `smoke_assembly.fingerprint`, the #11 end-to-end baseline) | yes |
| `testDataset/` | pipeline sample reads for smoke runs — lives at the repo root, referenced by path in the app | yes |
| `tests/_results/` | **live run outcomes / artifacts** — throwaway | no (gitignored) |

Principle: **outcomes are ephemeral and gitignored; only golden baselines are committed.**
Heavy experiments (throwaway conda installs, pipeline runs) write under `tests/_results/`
or a mktemp dir — never into the repo's real envs (`src/condaApp`, `src/condaTools`, …).

## Scope

These are targeted regression tests tied to specific fixes (each references its issue).
Two kinds of check live here:

- **Unit-level guards** (`tests/test_*.py`) — fast, stdlib `unittest`. Many pipeline scripts
  can't be imported standalone, so those tests use AST/text analysis of the source instead.
- **Full-chain harnesses** (`tests/harness/*.sh`) — heavier, run manually, prove real
  end-to-end behaviour. `verify_install.sh` clones the committed HEAD into a throwaway folder, runs its
  `install.sh`, checks each env holds exactly its lock's builds (none from Anaconda's channels, and
  `~/.condarc` untouched), then runs the clone's `verify_toolchain.sh` (guards
  [ADR-0008](../operations/decisions/ADR-0008-miniforge-app-and-tool-envs.md); pairs with the
  `test_envs.py` unit guard). The clone is a full install: its own harnesses run its smoke tests.

**install.sh's failures** (#398). `test_install_failures.py` runs the real `install.sh` with
`test_install_updates_envs.py`'s fake conda, whose failing creates can print a chosen error
(`creates_that(..., saying=[...])`): a full disk or quota (named, not retried, the rest `not tried`, shown
even when the log can't be written), no network (retried once, then stop), anything else (conda's last
lines, carry on); the free-space check on a fresh install (a stub `df`); `conda clean --tarballs` only
after a complete install, and not on a `CONDA_PKGS_DIRS` cache; and chapter 2 giving `install.sh`'s `NEEDED_GB`. Checked once against real conda
without root: no network with `unshare -rn bash install.sh` (and `HTTPS_PROXY` pointing nowhere); a full
disk with a 3 GB tmpfs mounted over the install folder inside `unshare -rm` (refused fresh by the `df`
check; with Miniforge installed by hand, filled and stopped; copied back to the same path on a real disk,
the re-run completed and `verify_toolchain.sh` passed).

A full end-to-end smoke test on `testDataset/` lives in `tests/harness/smoke_assembly.sh`
(issue #11) — the pipeline-level safety net. It runs the real assembly pipeline by calling
`assemblypipeline.assemble_batch()` directly, with no window or Qt (#14; before that it drove the Qt
window offscreen, and the goldens didn't move), and checks the genome is non-empty and plausible. Its pure checks are unit-guarded fast by `test_smoke_assembly_harness.py`.
The exact-match **golden baseline is approved** (2026-11-28, PR #39):
`tests/expected/smoke_assembly.fingerprint`. Run with
`--golden tests/expected/smoke_assembly.fingerprint` for full regression checking; it fails if the
assembled genome changes. The run is reproducible since #37 fixed random read ordering in stage 1. It
needs ~4 GB of memory ([ADR-0010](../operations/decisions/ADR-0010-assembly-memory-is-a-limit.md))
and isn't run in CI, which runs only the fast `test_*.py` suite. If a change is *meant* to alter the
genome, re-approve: confirm the new genome and replace the fingerprint file in the same PR.

`--with-failing-genome` (#12) runs a two-sample batch whose first sample has reads truncated
inside their first record. It checks that the bad sample is marked `FAILED` with no genome, that
the good sample still matches the golden, and that `batch_summary.txt` reports 1 of 2. Run it with
`--golden` whenever per-sample failover, the command runner or the input check changes. Since #86
the input check catches the bad reads before any tool reads them: the marker must name stage
"input check" and its message. (From #52 to #86, prinseq's own `ERROR:` line failed it in stage 1.)

`--with-failing-genome --via-window` (#126) runs that batch through the real assembly window,
offscreen, as a user would: the confs picked, the smoke settings chosen in its dropdowns, Run
pressed. On top of the checks above, it checks the window's end-of-batch dialog (a Warning saying
1 of 2) and that a timer on the GUI thread kept ticking throughout (no gap over 2 s). Run it
whenever the window or `utils/qtbatch.py` changes.

**Module smoke tests** (#66–#70) guard the other modules before their migration to the command runner
(#46–#50). They share `tests/harness/module_smoke.py`: run the module (since #133–#137 by calling its
headless pipeline directly; before, they drove the real Qt window offscreen), fingerprint
**every** output file (optionally in a canonical, order-independent form) and compare with a golden
manifest in `tests/expected/`. Pure parts are unit-tested in `test_module_smoke.py`.

- **Annotation** (#67): `bash tests/harness/smoke_annotation.sh --golden tests/expected/smoke_annotation.manifest`.
  It annotates the Merlin reference and the merlinVar golden genome (`tests/fixtures/annotation/`),
  ~11 min per genome. It checks plausibility (canonical genes such as UL55/UL83/UL123 annotated,
  150–200 genes, every internal stop in the CDS file explained in the warnings file, a protein for every
  gene but the pseudogenes), that the batch summary names the pseudogenes (#302), that the bases at each gene's
  and RNA's positions in the GFF are its sequence (#300, #304, #324),
  and the golden. Outputs are
  compared byte for byte (#246): the module runs its loci in sorted order and writes each locus's
  warnings as one paragraph, so the same genome gives the same files on every machine (before, it ran
  them in `os.listdir()` order and the outputs were compared sorted). `--twice` checks determinism; `--record`
  writes a new manifest (only when the checks pass). It also produced the Merlin GFF + CDS fixture
  in `tests/fixtures/snpcalling/` that the SNP-calling smoke test (#68) uses as input. Since the
  command-runner migration (#49), `<genome>_logFile.txt`, `<genome>_tools.log` and
  `batch_summary.txt` are left out of the fingerprint (the golden predates them; the summary is
  checked instead). `--with-failing-sample` puts `broken.fasta` (not FASTA) first: annotation's
  input check refuses it (#225, `GenomeFileError`; makeblastdb did before), so it must fail alone in
  stage "gene models" with `broken.fasta_FAILED` and no
  annotation files, the summary must say 2 of 3, and the two real genomes must still match the golden.
  Since #136 the harness calls `annotationpipeline.annotate_batch` directly, with no window.
  `--with-failing-sample --via-window` (#141) runs that batch through the real annotation window
  offscreen; it also checks the end-of-batch dialog (a Warning saying 2 of 3) and that a timer on the
  GUI thread never went more than 2 s without a tick, and reports the longest gap: annotation's
  in-process work (protein scoring, GFF refinement) holds the GIL on the worker thread (#175 was the same
  question for genotyping). Run it whenever the window or `utils/qtbatch.py` changes.

- **SNP calling** (#68): `bash tests/harness/smoke_snpcalling.sh --golden tests/expected/smoke_snpcalling.manifest`
  (~1 min). It runs the merlin and merlinVar reads against the Merlin reference, using the Merlin GFF +
  CDS from #67, with **threads pinned at 4** (lofreq's threshold depends on it, #63), base quality 30
  and deduplication on. Sanity: merlin ≤ 5 passing SNVs (actual: 0); merlinVar recovers ≥ 95% of the
  truth set `tests/fixtures/snpcalling/merlinVar_vs_merlin_snps.tsv` (nucmer, outside repeats; actual:
  3,893/3,893) with ≤ 5% of calls outside it (actual: 28 of 3,921; 25 of 3,918 before #344, 28 of 3,921 before #337). Normalised: the VCF date, the run
  folder and lofreq's random temp folder; BAMs are compared as header + sorted records (multi-threaded
  bowtie2 emits tied reads in varying order). Since the command-runner migration (#48), `<sample>_logFile.txt`,
  `<sample>_tools.log` and `batch_summary.txt` are left out of the fingerprint (the golden predates
  them; the summary is checked instead). `--with-failing-sample` puts `broken` (1,000 merlin pairs,
  one quality line cut short) first: the input check rejects it (#86; before, trim_galore did), so it
  must fail alone in stage "input check" with `broken_FAILED` and no VCF/BAM/tables, the summary must say 2 of 3, and merlin and
  merlinVar must still match the golden.
  Since #82/#73 each sample also delivers `<sample>_alignment_sorted.bam.bai` (fingerprinted as
  `samtools idxstats`, since its bytes follow the BAM's) and `<sample>_snpTable.txt`. The BAM is the one
  lofreq called from: it must carry read groups and a MarkDuplicates record with deduplication on, and
  neither with it off. The table must have its 7 key columns plus the sample, with one row per distinct
  coding SNP in `_snpEffect.txt`. Every effect is worked out again from the reference genome and its GFF,
  apart from the pipeline's code, and must agree (#330). **Deduplication = No** has its own golden:
  `bash tests/harness/smoke_snpcalling.sh --no-dedup --golden tests/expected/smoke_snpcalling_nodedup.manifest`.
  Before #82 that setting never called SNPs (lofreq had no BAM index); it passes the same sanity
  thresholds as Yes. Since #135 the harness calls `snpcallingpipeline.call_snps_batch` directly, with
  no window. `--with-failing-sample --via-window` (#140) runs that batch through the real SNP calling
  window offscreen, with deduplication on and the same settings chosen in its widgets (not with
  `--no-dedup`: a window test checks the dropdown's value); it also checks the end-of-batch dialog (a
  Warning saying 2 of 3) and that a timer on the GUI thread kept ticking (no gap over 2 s). Run it
  whenever the window or `utils/qtbatch.py` changes. Both goldens were re-recorded for #193 (the tools
  env): only the BAMs changed, by bowtie2's path in their `@PG` line (`src/conda/bin` →
  `src/condaTools/bin`); with that path mapped back they match the old goldens. Re-recorded again for #194
  (samtools 1.25): only the BAMs changed, by two new `@PG` lines (samtools view and sort); every
  alignment record is unchanged. Re-recorded again for #195 (bowtie2 2.5.5 in the current env): only
  the BAMs changed, by bowtie2's `@PG` line (version and `bowtie2-align-s-v256` in `src/condaCurrent/bin`);
  every alignment record is unchanged, MAPQ included. `smoke_snpcalling.manifest` was re-recorded again
  for #196 (picard 3.5.0): only the BAMs changed, by MarkDuplicates' `@PG` line (version, the new
  FLOW_* defaults); every record and the duplicates marked are unchanged. The no-dedup golden, which
  never runs MarkDuplicates, still matched. Both were re-recorded for #198 (lofreq 2.1.5): only the
  VCFs changed, because bioconda's 2.1.5 wrapper merges its regions with `bcftools concat` instead of
  `lofreq vcfset` (AF without trailing zeros, bcftools' and every region's header lines); the calls,
  AF values, QUAL and FILTER are identical, at `--threads` 1 and 4 alike.
  Those goldens held one run's time in `##bcftools_concatCommand=…; Date=`, so no other run matched
  them; the fingerprint replaces it with `<DATE>` (as it drops `##fileDate`), and both were
  re-recorded for #199 (the same records).
  Both were re-recorded for #337, which keeps each read whole but for its poly-G/C tail: every read
  gains up to 40 bases, so the BAMs and calls changed, approved by the maintainer. `merlin` still has no
  calls; its VCF changed only in its header (lofreq's quality threshold follows the coverage).
  `merlinVar` still finds all 3,893 known SNPs, lost 3 of its 28 calls in the repeats and gained none;
  the typical depth at a known SNP rose from 46 to 64 reads. `--read-length 100` (#337, CI's
  `snpcalling-100` job) cuts both samples' reads to 100 bases first and applies the same checks, with
  no golden: before #337 it gave no SNPs at all.
  Both were re-recorded again for #344, which aligns with `alignment.PILEUP_PAIRS` (`-X 1000 --dovetail`):
  pairs up to 1,000 bases apart, and pairs whose reads run past each other, now count, so the BAMs and
  calls changed, within the limits the maintainer approved in advance. `merlin` still has no calls.
  `merlinVar` still finds all 3,893 known SNPs, gained 3 calls in the repeats (1013, 194733, 197276) and
  lost none; the typical depth at a known SNP rose from 64 to 125 reads. `--read-length 100` gives 3,922.
  Since #341 the tools see plain names in the sample's temp folder (`sample_tempFolder/sample_…`), which
  the BAMs' `@PG` lines and lofreq's `##source` name; `fingerprints()` maps them back to the names before
  (`<sample>_4864985345_tempFolder/<sample>_…`), so the goldens didn't change. `--via-window` also checks
  that the folder the window was started from (the run's `work/`) is empty afterwards.
  Both were re-recorded for #340, which removes fastuniq from SNP calling, as approved in advance: with
  Yes, picard marks the identical pairs fastuniq used to remove, so the calls, their depth and GRACy's
  frequencies (DP4) are unchanged; only the BAMs and lofreq's QUAL at 11 calls (its own `AF` at 4) moved.
  With No every pair is kept: the same 3,921 calls in `merlinVar`, depth up by at most 2, frequencies by
  at most 0.0001. `merlin` still has no calls.

- **Reads filtering** (#69): `bash tests/harness/smoke_readsfiltering.sh --golden tests/expected/smoke_readsfiltering.manifest`
  (~1.5 min). It calls `readsfilteringpipeline.filter_batch` directly, with no window (#133; before, it
  drove the window offscreen). All five steps on, for merlin + merlinVar renamed to sampleA/sampleB, with
  threads pinned at 4. The host is a bowtie2 index of Merlin 100,001–110,000 and the recoding table is generated at
  run time. Sanity: read counts never increase, host removal takes 2–8% of reads (actual ~4.4%),
  renaming applied, ≥ 95% of Merlin covered (computed from the base count, not the module's "Percentage of
  bases covered" row, which was a fraction until #75) and ≥ 90% mapping. Since #76 the "original reads"
  rows describe the raw reads (aligned before host removal), so they must map ≥ 90% of the host-removed
  reads more than the filtered reads do; the filtered-reads rows must exist; and every percentage must be
  its own count over its own denominator. Normalised (each observed between two
  runs): FASTQs compared as sorted records (host removal's multi-threaded bowtie2 reorders reads),
  plot creation dates (eps/pdf/svg) and matplotlib's random SVG IDs. PDFs are decoded losslessly so a
  changed stream byte can't hide. Since the command-runner migration (#46), `<sample>_logFile.txt`,
  `<sample>_tools.log` and `batch_summary.txt` are left out of the fingerprint (the golden predates
  them; the summary is checked instead). `--with-failing-sample` puts `broken` (1,000 merlin pairs,
  one quality line cut short) first: the input check rejects it (#86; before, bowtie2 did at its first run),
  so it must fail alone in stage "input check", with `broken_FAILED` and no reads, plots or summaryTable column, the summary must say 2 of
  3, and sampleA/sampleB must still match the golden. `--with-failing-sample --via-window` (#138) runs
  that batch through the real reads filtering window offscreen: the files are picked in its file dialog
  (in reverse order) and the window pairs them (#145), so the batch runs in the window's order, with
  `broken` last and sampleB before sampleA; `summaryTable.txt` is fingerprinted with its sample
  columns in name order, which leaves a table already in that order (every golden) as it is. The same
  settings are set in its widgets. It also checks the end-of-batch dialog (a Warning saying 2 of 3) and that a timer on the GUI thread kept
  ticking (no gap over 2 s). Run is pressed from a folder of decoys (`keep.bam`, `keep.sam`,
  `sampleA_notes.txt`, `coverage.txt`): every one must still be there afterwards, unchanged, and no
  `.scratch_readsfiltering_*` folder may be left in the output (#144). Run it whenever the window or
  `utils/qtbatch.py` changes. The golden was re-recorded for #75 (summary
  percentages rounded to 2 decimals, breadth as 0–100): only `summaryTable.txt` changed, and its 14
  percentages were checked against the counts. It was re-recorded again for #76: the original-reads
  rows and plots now describe the raw reads, and filtered-reads rows and `_nh_tr_covPlot` plots were
  added. The filtered rows equal the old "original" values exactly, and the reads and deduplicated plots
  are unchanged. It was re-recorded for #193 (the app env's matplotlib 3.5.3 → 3.11.2): only the 24
  coverage plots changed, which look the same; the coverage data they draw is unchanged.

- **Genotyping** (#66): `bash tests/harness/smoke_genotyping.sh --golden tests/expected/smoke_genotyping.manifest`
  A likely mixed infection (#237): `bash tests/harness/smoke_genotyping.sh --mixed-sample` (~1 min, no
  golden) genotypes merlin's first 70,000 pairs plus 30,000 wgsim pairs (seed 237) from PAV11, a clinical
  strain differing from Merlin in 10 of 13 genes; those 10 must show both genotypes, Merlin's on top
  and PAV11's second at 0.10-0.45 (actual: 0.14-0.38; 0.13-0.38 before #249), the other 3 one, and the sample must carry that
  warning and no other (#293). It also shows #254 keeps a real minor strain: every PAV11 genotype is at full k-mer
  coverage here. #254's default (0.01) was calibrated on this mixture with PAV11 at 30%, 10% and 5%
  (wgsim seed 237, calibration only) and on two clinical samples: the lowest real minor, 5%'s ul74 G2B,
  is at 0.017.
  (~1 min 15 s). The one `jellyfish count -m 17 -s 100M` over both mates (#249; before it, one per mate
  and a `merge`) peaks at ~367 MB resident (#149; with the old `-s 6G` it was ~9.3 GB and was
  OOM-killed on the 9.7 GB dev box). `-s` is only jellyfish's initial hash size, doubled as needed, so
  it never changes the counts. Re-recorded for #249: the merge's hash was not marked canonical, so
  about half the database's k-mers were never found; every top call is unchanged, about twice as many
  k-mers match, and the ID cards, logs and plot changed. Module
  defaults (DB `mainDB_seqs_filtered.txt`, minimum genotype share 0.01, minimum reads 10), merlin + merlinVar,
  then the Plot drawing on both IDCards. Since #134 it calls `genotypingpipeline.genotype_batch` and
  `genotypeplot.plot_genotypes` directly, with no window. Sanity, against Merlin's genotypes in
  `fastaFiles/geneClassification.fasta`: merlin has Merlin's genotype as the top call in all 13 genes
  (actual: 13/13); merlinVar in ≥ 11 (actual: 12: its SNPs break ul73's G4D k-mers; #249's
  canonical lookups gave ul73 a G3B call on 1 of 117 k-mers, which #254's k-mer floor drops, so ul73 has
  no call and its log says why). Re-recorded for #254: merlinVar's ID card and log, and the plot;
  and for #293: the two logs, which gained the average coverage line and nothing else.
  Normalised: the log's "at HH:MM" times only; the plot PNG is byte-identical across runs (re-recorded
  for #193, the app env's matplotlib 3.5.3 → 3.11.2: only the PNG changed, and it looks the same). Since the
  command-runner migration (#47), the runner's `HH:MM:SS OK tool` log lines, `<sample>_1_tools.log`
  and `batch_summary.txt` are left out of the fingerprint (the golden predates them; the summary is
  checked instead). `--with-failing-sample` adds a sample the input check rejects (one quality line cut
  short; #86, before which bowtie2 did): it must fail alone in stage "input check" with `broken_1_FAILED` and no IDCard, the
  summary must say 2 of 3, and the other two must still match the golden. `--with-failing-sample
  --via-window` (#139) runs that batch through the real genotyping window offscreen, with the same
  settings typed into its fields; it also checks the end-of-batch dialog (a Warning saying 2 of 3) and
  that a timer on the GUI thread kept ticking (no gap over 2 s). Before #175 it failed: the worker's
  k-mer loading, which kept every k-mer of every read, starved the GUI thread of the GIL for 1–5 s at a
  time; with only the database's k-mers kept it passes (longest gap 1.1–1.5 s on the dev box). Genotype! is
  pressed from a folder of decoys (`mine.jf`, `counts.txt`, `null`, `alignmenthsbfy43223.bam`,
  `merlin_notes.txt`), reported on its own `start` line: every one must survive, unchanged, no
  `broken_1_IDCard.txt` may be left there and no `.scratch_genotyping_*` in the output (#152; the
  decoy helpers are `module_smoke.py`'s, shared with reads filtering). Run it
  whenever the window or `utils/qtbatch.py` changes. Every mode runs with the real jellyfish since #149
  (before, the dev box needed a scratch wrapper giving it `-s 100M`).

- **ENA submission** (#70): `bash tests/harness/smoke_dbsubmission.sh --golden tests/expected/smoke_dbsubmission.manifest`
  (~15 s). **It never contacts ENA.** curl and webin-cli are recording stubs: a `curl` put first on PATH
  (after `setupUi`, which puts the conda bins first, and conda ships a real curl), and a stand-in install
  tree, with the real `src/scripts` symlinked in, whose `src/condaCurrent/bin/java` is a stub. Each call is
  recorded with the password masked, and gets a canned ENA-style reply with fake accessions
  (PRJEB99001, ERS/ERX/ERR 900000n). The password is a sentinel that must appear in no file. The wrapper
  runs under `unshare -rn` (no network) with stdin from `/dev/null` (the module reads stdin, #90), and the
  harness refuses to start if DNS or a TCP connection works, so running the `.py` directly refuses.
  Inputs: the tables in `tests/fixtures/dbsubmission/`, and 250 merlin/merlinVar read pairs as
  sampleA/sampleB, gzipped at run time with mtime 0. Three modes, each with a freshly loaded module
  (the module keeps accessions in class attributes):
  `test` (test submission, new project + samples: `wwwdev.ebi.ac.uk`, webin `-test -submit`), `live`
  (not a test: `www.ebi.ac.uk`, `-submit`) and `existing` (accessions from the reads table). It
  fingerprints every file in each mode's working folder plus the call log. Sanity: no dialog; the
  expected files; the XMLs parse and carry the table values; the manifests carry the right study and
  sample; the exact expected calls (URL, `-test`, user, masked password, `-inputDir`);
  `accessionNumbersTable.txt`. Since #163 the working folder (`work/`) is the output folder, made by the
  pipeline, the batch runs from an empty `start/` folder that must stay empty, the stub webin-cli finds
  the FASTQs through `-inputDir` (no links in the working folder), and each sample's receipts are its
  own; the golden was re-recorded: the links and the two shared receipts gone, the per-sample receipts
  added (sampleB's hash as the old shared ones did), and the call logs changed only by `-inputDir`. **#91** (found by this test, fixed): in `existing` mode every
  sample got the reads table's last sample accession. The table must now hold each sample's own; the
  golden was re-recorded for the fix, and only `existing/accessionNumbersTable.txt` changed.
  Since the command-runner migration (#50), curl and webin-cli run from the install tree
  (`src/condaCurrent/bin/curl` is stubbed too; java and curl moved there in #196 and #200). `<sample>_logFile.txt`, `<sample>_tools.log`,
  `project_logFile.txt`, `project_tools.log` and `batch_summary.txt` are listed but left out of the
  fingerprint (the golden predates them; the summary is checked instead), and the one dialog must be
  the end-of-batch summary. The sentinel check covers the new logs: the password is a runner secret
  (`<hidden>`). `--with-failing-sample` puts `broken` first, with its own rows in run-time copies of the
  sample and reads tables (sampleB stays last, as when #91 was found) and empty FASTQs (there, so the
  tables check passes them, #351). Webin-cli rejects
  it, so it must fail alone in stage "reads submission" (tool java), with webin's `ERROR` lines in
  `broken_FAILED`. Its accession table row must keep its sample accession with no run or experiment.
  The summary must say 2 of 3, and the others must still match the golden (broken's row and calls are
  dropped from the fingerprint). The stubs number accessions by sample name, not call order.
  `--awkward-tables` (#348; CI runs it after the golden) runs the three modes on run-time copies of the
  tables saved as Excel saves tab-delimited text on Windows (Windows-1252, quoted cells, CRLF), with
  `&`, `<`, `>`, both quotes, accented letters and a line break inside a cell. Every sample must
  complete, and the XMLs and manifests must carry the values as typed (the line break as one space). Its
  files differ from the golden by design, so it takes no `--golden` or `--record`.
  `--bad-tables` (#351; CI runs it last) runs the three modes through the window on run-time copies of
  the sample and reads tables with sampleA's date and instrument emptied and sampleB's reads row gone.
  The window's Warning must list exactly those problems, with no curl or webin-cli call and no output
  folder made. Nothing is sent, so it takes no other option.
  Since #137 the harness calls `dbsubmissionpipeline.submit_batch` directly, with no window: the
  batch's results stand in for the end-of-batch dialog, and a `SubmissionStopped` is a failure.
  `--with-failing-sample --via-window` (#142) runs each mode's batch through the real ENA submission
  window offscreen (its three dropdowns set per mode, the tables and credentials entered, the output
  folder chosen through its folder dialog, Submit pressed from the start folder). It checks each mode's end-of-batch dialog (a Warning saying 2 of 3), that the
  GUI thread never went more than 2 s without a tick, measured from Submit to the dialog because
  `existing` finishes within a tick, and that the sentinel password is in nothing the window showed:
  terminal output or dialog text. Still no network. Run it whenever the window or `utils/qtbatch.py`
  changes.

- **The whole pipeline in one command** (#234): `bash tests/harness/smoke_pipeline.sh` (no golden;
  memory-heavy, as assembly is: run it alone, or as CI's `smoke (pipeline)` job). Runs the real
  `src/scripts/run_pipeline.py` on merlin and merlinVar (symlinked into a reads folder) with host removal
  against a seeded random 10 kb stand-in host index. Not reads filtering's Merlin window: in a full run
  that would remove 10 kb of the reads assembly and genotyping need, so here host removal runs and
  removes next to nothing. Requires exit code 0, every sample × stage `ok` or `warnings (...)` in
  `run_summary.tsv`, a full row per sample in `run_table.tsv` (#425), and no scratch folder left. Each stage folder must then pass that stage's own smoke
  checks, reused from its harness: reads filtering's read counts and Merlin breadth and mapping; a
  plausible genome per sample (assembly); the ID cards against Merlin's genotypes (genotyping); the
  canonical genes and gene count (annotation). SNP calling, in `5_snpCalling/<sample>/`, must have used
  the sample's own genome (the VCF's contig is its record; its `tools.log` names the genome, GFF and
  CDS), and a SNP table matching its `_snpEffect.txt`. Its reads are called against their own
  consensus, so at most 5 passing SNVs may lie outside the genome's repeats. A call whose 30 bp flank
  occurs again in the genome, on either strand, is in a repeat: it is listed, not counted. On #234's
  first CI run, merlinVar had 10 calls at 71-97%, all in HCMV's terminal and internal repeats; merlin had
  none. merlinVar's SNPs were simulated independently in each repeat copy, and the consensus doesn't keep
  differing copies apart (#278; ARCHITECTURE, Module 2), so these calls are expected. Not byte-compared
  with the stage goldens: the settings differ (no recoding, host removal on, a per-sample SNP reference). `--outputs <results>` re-checks an earlier run.
  Every file in a stage folder must also be one `fullpipeline.stage_files` names, or `--resume` would leave
  an earlier attempt's behind. `--resume` (#236, CI's mode) then starts a second run, kills it and its tools
  with `SIGKILL` while the first sample's SPAdes runs, and resumes it with the same command. The resumed run
  must pass the same checks, have kept the finished filtering, and deliver the same files as the first run:
  reads, genomes, ID cards, annotation and SNP tables. Logs, plots, BAMs and VCF `##` headers are left out,
  because they hold times and paths. The trimmed reads are compared as sorted read pairs, as host removal's
  multi-threaded bowtie2 reorders them. It takes twice as long.

`tests/harness/compare_scaffold_builder.sh` (#17) runs the Python 3 port of `scaffold_builder.py`
against the Python 2 original (from git) with real nucmer on three real stage-3 inputs
(`tests/fixtures/scaffold_builder/`), and requires byte-identical output. It needs the old Python 2 env
(`src/conda2`), so it only runs on installs that still have it; `test_scaffold_builder_py3.py` keeps the
same comparison in CI using outputs recorded from the Python 2 original.

`tests/harness/compare_legacy_env.sh <merlinVar run dir>` (#17) runs each tool that moved from
`src/conda2` to `src/condaLegacy` (bcftools consensus, lofreq call-parallel, nucmer/show-coords,
ragout) from both envs on real inputs and requires identical output; it also needs `src/conda2`.

`--variant-reads` (#44) assembles `merlinVar_*` (Merlin + 4,000 SNPs) instead of `merlin_*`. The
plain reads yield 0 variants, so only this run exercises variant calling and consensus (stages 4
and 6). Its genome carries ~3,900 SNPs vs Merlin and is checked against
`tests/expected/smoke_assembly_var.fingerprint`:
`bash tests/harness/smoke_assembly.sh --variant-reads --golden tests/expected/smoke_assembly_var.fingerprint`.
Re-recorded for #321 (a correction from 2 reads, pairs up to 1,000 bases apart): 45 single bases changed, all in
the terminal repeats (1–1,430, 195,262–197,309, 234,376–236,100), where the copies' reads pile together (#278);
the length is unchanged.

`--coverage-gap` (#58) assembles reads with two deliberate **gaps** (see the glossary in
`ARCHITECTURE.md`), so stage 5's gap-closing path (`maskLowCoverage.py`, the two join helpers and the
splice into the genome) runs end to end; neither plain read set leaves a gap.
- **Window A** (Merlin 60,001–61,000) is removed from the assembly reads only, so the fill reads
  should close it. **Window B** (120,001–121,000) is removed from both, so it must be left open.
- The pairs to remove are listed in `tests/fixtures/coverage_gap/` (written once by
  `tests/harness/make_coverage_gap_fixture.py`, from a bowtie2 alignment to Merlin). The harness
  filters testDataset's FASTQs by name at run time.
- The filtered reads go to a folder called `gap reads (Smith & Jones's; 2026)`, which the tools can't
  handle themselves: the run shows that reads can be anywhere (#284). `--missing-end` uses it too.
- **Six checks:**
  1. the sample completes and its genome is plausible;
  2. `joinScaffolds_careful.py` ran for a gap at each window, within ±2 kb once placed in the
     stage-5 input;
  3. A is closed: a `joined_*` file, and 1,900–2,100 bp with no N between Merlin's flanks;
  4. B is left open and reported: no `joined_*` file, and it's listed in `notRefined.txt` (#99) and in
     `logFile.log`, whose position must cover B's block of N in the delivered genome (#296); A must be in
     neither;
  5. every flank appears once;
  6. no near-end gap is reported (#103). The genome's first and last few bases always thin out, and
     stage 5 must skip those *edge tapers* rather than report them. (A window C near the start was
     tried and dropped: with no reads there the assembly just starts after it, so no gap forms. That
     became the `--missing-end` run, below.)

  The flanks are 200 bp of Merlin, 500–700 bp out from each window. Closer in, the genome correctly
  isn't Merlin: the fill reads' SNPs remain at A, and B's Ns spill a few bp past it.
- **Golden** `tests/expected/smoke_assembly_gap.fingerprint`, from three identical runs: 235,645 bp
  with 1,020 N (B). Re-recorded for #321: one base, 61,032 (Merlin 61,033), now Merlin's (the assembly reads were thin
  beside window A); nothing else changed, the warnings and low-coverage list included.
- The run takes ~8 min and ~4 GB, so **run it alone**. It is **required for any change to stage 5,
  `maskLowCoverage.py`, the join helpers or what they call**:
  `bash tests/harness/smoke_assembly.sh --coverage-gap --golden tests/expected/smoke_assembly_gap.fingerprint`.
  It can't be combined with `--variant-reads` or `--with-failing-genome`.

`--missing-end` (#116) is the coverage-gap run with **window C** (Merlin 1,501–2,500) also removed
from the assembly reads only (`tests/fixtures/coverage_gap/merlin_missing_end_remove.txt`, a separate
list, so the coverage-gap golden is unaffected). No assembled sequence reaches past C, so before
#122 the genome started later than Merlin's, a **missing end** (glossary), reported at about 2.5 kb.
Since #122 stage 6 retries the end with the fill reads, which cover C, so the 5' end is rebuilt.
Checks: the sample completes; `logFile.log` says `5' end rebuilt from the fill reads (the assembly
reads didn't reach it)`, not the 3' one, and reports no missing end; the log gives B's position in the
delivered genome, about 2.5 kb on from stage 5's (#296); the batch summary has only
`1 gap left open`. **By the fixture's design the fill reads are merlinVar's,** so the rebuilt end
carries merlinVar's SNPs in Merlin 1,501–2,500 (where the assembly reads can't correct them). It had
merlinVar's G at 2,514 too, at the edge where the assembly reads were thin, until #321 let 2 reads correct it.
Golden: `tests/expected/smoke_assembly_missing_end.fingerprint` (re-recorded in #122: 235,645 bp; again in
#321: the bases at Merlin 2,514 and 61,033 now Merlin's, nothing else changed). ~8 min,
~4 GB, run it alone; **required for any change to stage 6's end handling (`completeGenome2.py`) or
`genomeends.py`**:
`bash tests/harness/smoke_assembly.sh --missing-end --golden tests/expected/smoke_assembly_missing_end.fingerprint`.
Every other assembly smoke run fails if `logFile.log` reports a missing end: their genomes have both ends.

**No HCMV reads** (#289). `test_no_hcmv_reads.py` runs reads filtering and genotyping with the real tools on
small samples made from Merlin, a random host genome and random sequence: none match HCMV, filtering
removes the only ones that do, or no reads are left; each completes with its warning. A file with no reads
fails the input check in all four read modules, and a full run skips the later stages with exit code 0.

**One coverage plot** (#400). `test_coverage_plot_choice.py`, with the same real-tools fixture, filters HCMV reads with
each set of tasks (all three, no deduplication, trimming only, deduplication only, none) and checks that exactly
one plot is drawn, of the most-filtered reads, while every set keeps its Merlin rows; and that with no HCMV in the
most-filtered reads there is no plot, even if the original reads had some, and one log line. The reads filtering
smoke golden has only the `_nh_tr_dd` plots.

**Spelling** (#404). `test_message_spelling.py` reads every string in GRACy's own Python (not docstrings, not the
envs, not the third-party `scaffold_builder.py`) and fails on the misspellings #404 corrected and the American
spellings it replaced (*analyzing*, *normalizing*, *center*; ENA's `center` column is allowed). It catches only
those words: add one when a new mistake is found.

**Duplicated regions** (#282). `test_duplicatedregions.py` checks genomes built from Merlin and PAV11, with
the real blastn and k-mer database: a PAV11 stretch after Merlin's own, PAV11's RL12 (too unlike Merlin to
align) and the same genotype twice are found; Merlin itself, 4,000 SNPs, 950 bp, an opposite copy and AD169
aren't. The assembly smoke runs' batch summary checks catch a false warning. No smoke run has a real
duplication: one takes a mixture's full assembly, done by hand on #282's PR.

**Batch summary** (#123). Every assembly smoke run also checks merlin's line under "Completed with
warnings:" in `batch_summary.txt`: `1 gap left open; 1,NNN bases (0.N%) covered by fewer than 10 reads`
for `--coverage-gap` and `--missing-end` (window B), and no warnings at all for the
plain, variant and `--with-failing-genome` runs, whose summary must read as before #123.

**Threads and memory** (#298). `test_assembly_limits.py` runs the helpers with stand-in tools: the chosen
threads and limit reach SPAdes, jellyfish and the read normalisation, no assembly script has a fixed thread
count, and SPAdes runs that fail, with and without running out of memory, are reported.
`test_mergemates_deterministic.py` also runs stage 1's mate pairing under a 250 MB cap, which holding its
60,000 read pairs would exceed (#323).

**Low coverage** (#297). `test_lowcoverage.py` checks which bases count as thin, the two files and the text,
runs the check with the real tools on a small made-up genome (a hole, one the fill reads cover, duplicates),
and runs stage 6 with its tools faked. Every assembly smoke run checks the two files beside the genome:
nothing is listed, except window B alone in `--coverage-gap` and `--missing-end` (window A, closed with the
fill reads, must not be).

**Stage time lines** (#128). Every assembly smoke run also checks that each of the six stages has its
`started at HH:MM` and `ended at HH:MM` lines in `logFile.log`, each ending straight after the time
(before #128 three of them ran into the next line). `test_assemblypipeline.py`'s `LogFileText` checks
the header lines and that a stage switched off with its output missing fails once, naming the file,
with no "Now exiting" or "ERROR!" lines (CI, no tools).

**The headless genotyping pipeline** (#134). `test_genotypingpipeline.py` runs `genotype_batch()` with no
Qt, numpy, matplotlib or toolchain, so it runs in CI: samples whose reads fail the input check drive the
batch (markers, `batch_summary.txt`, sorted order, `on_sample`, the scratch folder) and each of
`check_inputs()`'s checks, and `_reads_kmers` (#175): on a tiny FASTQ its dict equals the full k-mer
index (built by the test) cut down to the wanted k-mers, the same reads in the same order, and the
wanted set is the database's k-mers plus their reverse complements. `test_genotypeplot.py` draws a plot with no Qt (skipped without matplotlib),
and 15 and 50 cards (#168: every name inside the name panel, none overlapping, every radius positive);
`test_genotyping_window.py` drives the window offscreen with the pipeline and the plot replaced by
recorders, including the three number checks and Plot's cancels and drawing error (#168: no abort); the fake batch runs on the window's worker thread (#139):
the window keeps answering, its inputs and Plot are disabled and closing is refused while the batch runs,
and a crash is reported.

**The headless ENA submission pipeline** (#137). `test_dbsubmissionpipeline.py` runs `submit_batch()`
with no Qt and no network, so it runs in CI: a fake installation holds the submission template and
stub `curl` and `java` scripts that answer as the drop box and webin-cli do, or fail. It checks that
the password is in no `repr`, file or log line after a failed project creation; both
`SubmissionStopped` cases (no summary, no table); per-sample failover; fresh accessions on a second
run; selection order and `on_sample`; the batch folder, which it makes (#163); webin-cli's `-inputDir`
and no FASTQ links; each sample's own receipts; a completed sample's result carrying its log, and only
the summary printed to the terminal (#165); the accession table kept up to date as the batch runs
(#173: a `KeyboardInterrupt` during sample 2's upload leaves sample 1's full row and sample 2's sample
accession, the stub webin-cli finds the sample's accession on disk before its upload, no `.tmp` left); and `check_inputs()`'s checks, among them the
output folder (blank is no folder) and a folder that already holds a submission's records (#163).
`test_ena_table_checks.py` covers the tables check (#351): a missing or repeated row, a short row, a
filled extra column, an empty required cell, a missing FASTQ, every problem listed at once with nothing
sent, and an empty optional last cell accepted. `test_ena_collection_date.py` covers #349's date and
country, `test_ena_tables.py` #348's reading and escaping.
`test_readpairs.py` covers `get_prefix(gz=True)`, and `pair_reads()` for every read module (#145): each
accepted style, plain and gzipped, mates in different folders, and each problem that refuses a
selection. Each read window's tests choose files through its patched file dialog (the shared
`tests/selectingfiles.py`): a shuffled selection pairs by name, and a stray read 1 refuses the selection.
Genotyping's, SNP calling's, annotation's and ENA submission's (#163) window tests share `tests/outputfolder.py` (#150): the
output-folder entry starts empty with a placeholder, Run without a folder warns and creates nothing (a
blank entry too), and a cancelled folder dialog keeps the chosen folder; each pipeline's `check_inputs`
treats a blank `batch_dir` as no folder. Every window's `DuringABatch` (a batch held on its worker
thread) ends it through the shared `tests/heldbatch.py` (#207): its cleanup releases the batch and
waits for it to end while the window still exists, so a test that fails before its own `finish()` is
an ordinary `FAIL`; before, the batch ended on deleted widgets and PyQt aborted the run with no `FAIL`
line. `test_heldbatch.py` runs each file's `DuringABatch` in a subprocess with a deliberate failure
first, and expects that one failure and nothing else. `test_dbsubmission_window.py` drives the window
offscreen with `submit_batch` replaced by fakes, which run on the window's worker thread (#142). It checks
the "ENA submission stopped" Warning for a `SubmissionStopped` (not the crash report), that its 15 inputs
are disabled while the batch runs, and that closing is refused with ENA's longer message. It also checks
that the password shows as `<hidden>` in a stop or crash, in the log, on the terminal and in the dialog.
Since #165 it also checks that a cancelled file dialog clears the selection without raising (it raised
`IndexError`, which aborts the window under PyQt 5.9), that the input folder is worked out from the
pairs, and that the current sample is marked `  <---` whatever its file name style.
`test_qtbatch.py` covers `guard_close`'s optional message (#142) and its default, `CLOSE_REFUSED`.

**The headless annotation pipeline** (#136). `test_annotationpipeline.py` runs `annotate_batch()` with
no Qt or toolchain (Biopython only), so it runs in CI: genomes whose FASTA isn't there fail in stage
"gene models" before any tool runs and drive the batch (`<genome>_FAILED`, `batch_summary.txt`, selection
order, `on_sample`, the scratch folder), plus `check_inputs()`'s two checks, `reverse_complement` and
`check_cds` pinned as they are, and that no locus ends the loop over the loci any more (#167; master's
`break` at line 453 did). `AMissingGene` (#186) runs `_gene_models` on a two-locus fixture (B a real one-exon gene) with
canned tblastn and exonerate outputs: no tblastn hit, no exonerate alignment, and no alignment in the
refinement each skip A with its warning and annotate B, in a thread with a 30 s timeout (two of them
hung before); the batch summary names the missing loci. `AFrameshiftedModel` (#190) reuses it with
frameshift attributes on chosen exons: a written first-pass or refined model's frameshifts give one
warnings-file line per exon and one summary phrase, a first-pass model thrown away for refinement gives
none, and the GFF and CDS are unchanged. `WeakHitsAndTheGenomesEdges` (#212): a 3.4 hit is a missing
gene, 1.7e-16 and 1e-10 are annotated, the lowest e-value in the hits file decides; a positive-strand
gene next to position 1 (whose start search wrapped round to an ATG at the genome's end, a start of
-5) and a negative-strand gene ending at the genome's end stop their searches at the edge; the GFF
refuses a feature outside the genome. `TheNegativeStrandsDownstreamStartSearch` (#167), on two
constructed negative-strand genomes: a stop before the first ATG stops pass 1's downstream start search
(it used to take the ATG past it), and a window with no ATG ending on a stop no longer ends the loop
(A and B are both annotated; the GFF was empty). `AlternativeStartCodons` (#216): the table holds UL30A's ACG only, translated
with Met first (also in the proteins file); a negative-strand model one codon short of an ACG finds
it upstream when the locus is in the table and stays incomplete when it isn't; a negative-strand ATG
gene with a bad stop has no start search; a positive and a negative copy of one gene get exactly the
same notes (#247: the negative strand's "codon(s)" is gone). `ALongerPickedModel` (#221): when the picked
model is 50 aa and another model among the hits has the gene's 10, the gene is complete in pass 1, and
in pass 2 for a negative-strand start moved 6 codons (as RL5A); the picked model is still the one
aligned; with no model among the hits within 10 aa, or a fitting model in `proteinDB` without a hit,
it stays incomplete. `ThePositiveStrandsSearches` (#223): a positive-strand start 6 codons into the
model is found by the refinement, with mirrored coordinates and, on `mirrored_genome` (#251: the
two strands read the same codons upstream of A too, which `strand_genome`'s don't), the same whole
paragraph on both strands, both passes, the positive strand now writing `- Looking for start codon
upstream....`; when no start is found either way, both strands' refinements end the search with `Start
codon could not be found at this stage`; `ASearchThatFindsNothing` (#260), on mirrored genomes (with
`downstream_edge` for a stop search that reaches the genome's edge on either strand): a pass-1 stop
search that runs out of its window or reaches the edge sends the locus to refinement on both strands
(the negative strand's wrote a valid ORF); each search that runs out says so, with its window (29
codons there: the model's 10 minus the gene's 11 plus 30), once per pass, alike on both strands; a gene
much longer than its model searches nothing and says `within 0 codons`; a stop one codon past a one- or two-exon positive-strand model, in pass 1 or pass 2,
extends the last exon (the first unchanged), the gene ends there, and the CDS holds both exons.
`TheLociRunInSortedOrder` (#246): with `listdir` patched to an unsorted list, the loci run in sorted
file-name order. `OneParagraphPerLocus` (#246) checks the whole warnings file: a refined, a missing and
a searching locus, a refined one with a frameshift, and a refined one whose CDS fails its check (with
and without a search, and with a frameshift) are each one paragraph, with one blank line after and
none before, the failed one written once. `test_smoke_annotation_harness.py`'s `OutputsComparedAsWritten`
(#246): the same warnings grouped differently, GFF lines or FASTA records in another order, give
different fingerprints. `OneWordingPerEvent` (#247): a start or stop moved 1 codon says `1 codon`,
otherwise `N codons` (0 and 6 checked); pass 1 and pass 2 word the same search alike (a positive-strand
late start, and a negative-strand start found upstream: "dowstream", "upstrean" and pass 1's missing
`!` were the differences). `AMissingGene.annotate()` also checks every fixture's warnings file for the
old misspellings, double spaces and trailing whitespace (`assertWordedOneWay`).
`test_annotation_window.py` drives the window offscreen with `annotate_batch` replaced by fakes,
which run on the window's worker thread (#141): the window keeps answering, its 4 inputs are disabled
and closing is refused while the batch runs, and a crash is reported in the log and on the terminal.

**Long non-coding RNAs** (#304). `test_lncrna.py` runs the lncRNA stage with the real script on made-up genomes:
each RNA is written as it reads, whichever strand it is on and whichever way round the genome is, and one with
too little of it found, or no match, is reported in the warnings file and the batch summary.

**Lowercase sequence** (#303). `test_lowercase_sequence.py` checks that small letters give the same results as
capitals: annotation's copy of the genome (any line ending; the name line and the user's file unchanged);
UL53 annotated with the real tools, with the gene, its start, its stop or the whole genome in lowercase, whole
and with an early stop; `polyAn.py`'s effects for codons wholly or partly in lowercase, on both strands; and
GapFiller, run for real on a gap it closes by an overlap, writing only capitals.

**Where a gene ends** (#324). `test_gene_ends.py` annotates made-up genomes, on both strands, with genes of one and
three exons: valid, shortened, incomplete and pseudogenes, with the stop codon in place, searched for or not found,
up to the genome's last base. Each gene's positions in the GFF must spell its CDS record.

**Exon order** (#342). `test_exon_order.py` moves a gene of two or three exons across position 10,000 or 100,000,
on both strands and in either pass: its exons must be joined in the genome's order, not sorted as text.

**N blocks close together** (#383). `test_close_n_blocks.py` checks `nblocks.merge_close` (blocks 1, 2, 49 and
50 bases apart, three in a row, at the genome ends, lowercase, the length kept), that `assemblypipeline.gap_fill`
gives GapFiller the merged genome and logs each merge, and that both GapFiller runs merge first (the third, on the centre scaffold, is gone: #391). The real
GapFiller: `src/condaApp/bin/python tests/harness/gapfiller_close_blocks.py [--pairs 8000 --skip 8000]` (~1 min)
puts a 5-N and an 8-N block 1 to 60 bases apart at 60 sites of Merlin, runs GapFiller on the genome as given
and merged, and judges each site against Merlin; it fails if a merged site is wrong or lost. At 16,000, 8,000
and 4,000 pairs none was (as given: 29, 28 and 15 sites wrong or lost). It counts *overlap* separately: one `N`
between two extensions GapFiller didn't join, a few bases written twice, which happens with any gap. At 2,000
pairs one site 52 apart is lost either way: a single block there is lost too.

**GapFiller near the genome's ends** (#384). `test_gapfiller_ends.py` checks `gapends.ends_changed` (bases lost
after a gap 100 and 400 in, as measured; changed or lost first bases; a gap near the end; a loss beyond the
1,000-base window; the 10 trimmed bases; stretches out of order; ends that are `N`; no gaps), that
`assemblypipeline.gap_fill` moves a damaged output aside, logs it and returns the genome as given, and that
stages 3 and 6 carry forward what it returns. The real GapFiller:
`src/condaApp/bin/python tests/harness/gapfiller_near_start.py [--pairs 8000 --skip 8000]` (~1 min) puts a
15-N gap 5 to 1,500 bases from Merlin's start and 20 and 40 from its end; it fails unless every gap 5 to 400 in
except 300 is rejected, 600 and 1,500 are right, and the end gaps pass. Skipping 0, 8,000 and 16,000 pairs gave
the same result; at 300 only the 10 trimmed bases are lost, which the check can't see.

**Consensus evidence** (#321). `test_consensus_evidence.py` runs `varscanFilter.py` on written VCFs (a single-base
change from 2 reads is kept; an insertion or deletion needs 8 reads and a p-value of at most 0.01), records
`consensusPortion`'s commands (bowtie2 `-X 1000 --dovetail`, varscan `--p-value 1 --min-coverage 2`), and checks in
the source that the last round aligns the same way and the other alignments don't change.

**SNP effects** (#330). `test_snp_effects.py` runs `polyAn.py` on a made-up genome with one- and three-exon genes on
both strands: every exon, codons split by an intron, the first and last base, an `N`, lowercase, a gene outside the
genome. It also checks that files from different genomes fail the sample before any tool runs, and that a few
genes that differ from the CDS file only give a warning.

**The headless SNP calling pipeline** (#135). `test_snpcallingpipeline.py` runs `call_snps_batch()` with
no Qt or toolchain, so it runs in CI: samples whose reads fail the input check, or whose reads pass and
fail at the reference index, drive the batch (`<sample>_FAILED` markers, `batch_summary.txt`, selection
order, `on_sample`, the temp folder in the scratch folder) and each of `check_inputs()`'s five checks, in
order. `test_snpcalling_window.py` drives the window offscreen with `call_snps_batch` replaced by fakes,
which run on the window's worker thread (#140): the window keeps answering, its 13 inputs are disabled
and closing is refused while the batch runs, and a crash is reported in the log and on the terminal. Each
batch works in a fresh `.scratch_snpcalling_*` folder inside the output folder, removed when it ends, so
nothing is left where GRACy was started (#341). `test_snpcalling_any_name.py` runs SNP calling with the
real tools (about 15 s) on reads named `s 1 (x)&[y]é` in a folder `a b (1)é`, a genome
`g h(1)&'[é].fasta` and an output folder whose name holds every character `test_path_characters.py`
tries: the sample completes, its results are named after it, and its VCF names the user's genome (#341).
`test_snpcalling_duplicates.py` runs it with the real tools (about 25 s) on 8,000 `merlinVar` pairs, each
there three times (#340): with No the median usable reads is about three times Yes's, and the log says
duplicates were kept; with Yes the log's `duplicates:` line, from picard's metrics, says about two thirds
were marked. On `master` No gave the same depth as Yes: fastuniq removed the copies whatever the setting.

**The headless reads filtering pipeline** (#133). `test_readsfilteringpipeline.py` runs `filter_batch()`
with no Qt, numpy, matplotlib or toolchain, so it runs in CI: with every step off a sample runs no tool,
and a sample whose reads fail the input check fails before any tool runs. It checks the results, the
`<prefix>_FAILED` marker, `summaryTable.txt`, recoding, `on_sample`, the scratch folder, the recoding
table's six faults and its parser (#146: each refuses the batch before anything runs), that no reads file
is replaced (#287: five ways it happened, each refused with every file unchanged) and each of
`check_inputs()`'s checks. `test_coverageplot.py` draws a plot with no Qt (skipped without matplotlib);
`test_readsfiltering_window.py` drives the window offscreen with `filter_batch` replaced by fakes, which
run on the window's worker thread (#138): the window keeps answering, its inputs are disabled and closing
is refused while the batch runs, and a crash is reported. Each batch gets a fresh scratch folder inside
the output folder, gone after a finish or a crash, and the start folder is left alone (#144);
`test_scratchfolder.py` covers the helper.

**The headless assembly pipeline** (#14, ADR-0007). `test_assemblypipeline.py` runs
`assemble_batch()` / `assemble_sample()` with no Qt and no toolchain, so it runs in CI: a sample whose
reads fail the input check fails before any tool runs, which is enough to check the result, the FAILED
marker, `batch_summary.txt`, the `log` and `on_sample` callbacks and that the caller's working
directory is given back. A fake installation (as in `test_toolrunner.py`) shows the run settings
reaching the tools. `test_assembly_window.py` drives the window offscreen (skipped without PyQt5): with
`assemble_batch` replaced by a recorder it checks the run settings come from the dropdowns, an invalid
conf runs nothing and the dialog shows the results; one test runs a real batch whose sample fails the
input check. The stage-level wiring guards (`test_assembly_migrated_stages.py`, `test_gapreport.py`,
`test_genomeends.py`, `test_duplicatedregions.py`, …) read `src/scripts/utils/assemblypipeline.py`.

**Confs from read files** (#191). `test_confs_from_reads.py` runs `assemblyconf.plan_confs()` /
`confs_from_reads()` on temporary folders of small FASTQs, Qt-free, so it runs in CI: fill-read
matching (same stem, either name longer, the longest wins, a tie and no match are problems, unused fill
pairs only noted), the default fill (`_dd` sibling, else the assembly reads, or none), names (codes
removed, a lab suffix kept, duplicates and spaces refused), the template (copied with its comments,
name and paths replaced, a bad or missing one reported), the output folder (blank refused, an existing
conf never overwritten, an existing sample folder marked), a round trip (every conf passes `load_all`;
the bundled template gives the hand-written smoke conf's `AssemblyConfig`, its fill reads renamed
`merlin_original_*` since `merlinVar` doesn't match `merlin` by stem), and `make_confs.py` (exit codes,
files). `test_assembly_window.py`'s `CreatingSamplesFromReads` drives the dialog offscreen with its
`exec_` replaced: the preview, problems disabling Create, "No fill reads", Create loading the confs as
the selection, Cancel writing nothing; the button is disabled during a batch.

**Intermediate files** (#129). `test_intermediates.py` builds a fake sample folder from the real file
list a plain smoke run left before #129 (`tests/fixtures/intermediates/plain_smoke_merlin_files.txt`,
175 files) and checks exactly the keep-list survives. `test_assemblypipeline.py`'s `IntermediateFiles`
runs a sample with every stage switched off (no tools) to check the pipeline removes them only when a
sample completes with the setting at `No`. Every smoke run except `--coverage-gap` (whose checks read
stage 5's joined pieces, so it keeps them) then checks merlin's folder holds exactly the keep-list,
its log has the removal line, and with `--with-failing-genome` the failed sample wasn't cleaned.

**GUI windows** (#108). `tests/harness/probe_window.py` opens a module window through its real
`__main__`, exactly as the launcher starts it. It replaces `QApplication.exec_()` to print one JSON
line and exit, reporting:
- the scale Qt applied;
- the font DPI the module set for Qt;
- any label, button or checkbox whose text is wider than its widget, which is the "cut off" symptom.

`test_module_scaling.py` runs it for all six modules at 1×, 1.5× and 2× (`GRACY_SCALE`), offscreen,
about 6 s in all, and skips without PyQt5, as in CI. The offscreen platform always draws text at
100 dpi, slightly wider than the 96 dpi the modules ask for, so the fit check is a little stricter
than the real display.

A widget that's widened or moved must still pass that test, and must still not overlap its
neighbours. The tests don't check overlap, so check it by eye in the `setGeometry` lines.

The real-display path, `Xft.dpi` read through libX11 on the xcb platform, was checked by hand
(recorded on PR #114). It isn't run in CI.
