# Decisions (ADRs)

Architecture Decision Records — append-only. A decision earns an ADR if it gates work or a future
reader would otherwise have to reverse-engineer it from code/PRs.

Next free number: **ADR-0016**.

Use `_template.md` as the starting point for a new record.

## Records

- [ADR-0001](ADR-0001-pin-miniconda3-py37.md) — Pin the Miniconda3 installer to a Python-3.7 build (accepted, 2026-07-23; superseded by ADR-0008).
- [ADR-0002](ADR-0002-spades-dedicated-env.md) — Run SPAdes 4.x from a dedicated env (`src/condaSpades`) (accepted, 2026-07-24).
- [ADR-0003](ADR-0003-keep-jellyfish-1g-require-ram.md) — Keep jellyfish `-s 1G`; require ~10 GB of memory to run an assembly (accepted, 2026-11-28; superseded by ADR-0010).
- [ADR-0004](ADR-0004-command-runner.md) — Command runner: fail loudly, fail over per sample, no shell (accepted, 2026-11-28; #12). Addendum 2026-12-05: stderr failure patterns for tools that exit 0 on error (#52).
- [ADR-0005](ADR-0005-replace-python2-env-with-condalegacy.md) — Replace the Python 2 env with `condaLegacy` (Python 3.6), versions held except Ragout (accepted, 2026-11-29; #17).
- [ADR-0006](ADR-0006-fastq-input-check.md) — Check every input FASTQ's structure before a sample runs, always; reject gzip (accepted, 2026-12-05; #86).
- [ADR-0007](ADR-0007-headless-assembly-pipeline.md) — The assembly pipeline runs headless in `utils/assemblypipeline.py` (`assemble_batch` / `assemble_sample`, `RunSettings`, `log` callback); the GUI is a thin adapter; moved, not rewritten (accepted, 2026-12-06; #14).
- [ADR-0008](ADR-0008-miniforge-app-and-tool-envs.md) — Miniforge (conda-forge and bioconda only); GRACy's Python in an app env (`src/condaApp`, 3.12) separate from the tools (`src/condaTools`, unchanged); each env a file and an explicit lock; the path to `current` (accepted, 2026-12-08; #193; supersedes ADR-0001).
- [ADR-0009](ADR-0009-markdown-user-manual.md) — A Markdown user manual in `docs/manual/`, built to PDF with pandoc and typst from a docs env, scripted offscreen screenshots, kept current in the PR that changes behaviour (accepted, 2026-12-11; #118). Addendum 2026-12-11: the env is `envs/docs.yml`; the Tkinter launcher can't be captured offscreen (#266). Addendum 2026-12-12: it is grabbed from a private Xvfb (#267).
- [ADR-0010](ADR-0010-assembly-memory-is-a-limit.md) — Assembly's memory setting is a limit, given to SPAdes and the read normalisation; the threads setting reaches every step; jellyfish starts at `-s 10M` (accepted, 2026-12-13; #298; supersedes ADR-0003). Addendum 2026-12-14: stage 1 no longer holds the reads (#323).
- [ADR-0011](ADR-0011-resume-from-a-run-record.md) — A stopped whole-pipeline run is resumed by whole stages, from an append-only run record (`run_state.jsonl`); one GRACy version per run by default (accepted, 2026-12-14; #236).
- [ADR-0012](ADR-0012-consensus-corrections-from-two-reads.md) — A consensus correction of one base needs 2 reads; insertions and deletions keep varscan's default evidence; the correction alignments count pairs up to 1,000 bases apart and reads that run past each other (`-X 1000 --dovetail`) (accepted, 2026-12-15; #321; SNP calling the same, #344, in an addendum).
- [ADR-0013](ADR-0013-the-fork-is-gracy-ng-from-1-0-0.md) — The fork is GRACy-NG; semantic versions from 1.0.0, written in `pyproject.toml` and `CITATION.cff` only; files keep their names (accepted, 2026-12-17; #394).
- [ADR-0014](ADR-0014-a-share-is-judged-against-its-k-mers.md) — A genotype's share is judged against the k-mers behind it: a second call is dropped when its reads per k-mer is 5x the gene's main call's and its k-mer coverage is at most 0.10 (accepted, 2026-12-19; #406).
- [ADR-0015](ADR-0015-scaffold-from-500-base-blocks-with-a-known-base-floor.md) — Stage 3 scaffolds from 500- and 100-base blocks, because ragout's largest block size sets the frame and drops shorter contigs; a scaffold needs 150,000 known bases from the sample's own contigs or the sample fails (accepted, 2026-12-19; #407). Addendum 2026-12-23: the same floor judges the contigs when the scaffolding step fails before a scaffold exists (#431).
