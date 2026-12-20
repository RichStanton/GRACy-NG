# ADR-0014 — A genotype's share is judged against the k-mers behind it

- **Status:** accepted
- **Date:** 2026-12-19

## Context

Genotyping reports each genotype's **share** of a gene's matching reads. A share counts reads, not how
much of the genotype was seen. Where a genotype has two k-mers in a region the sample covers deeply,
every read crossing them matches, so those two k-mers can carry a large share of the gene while almost
none of the genotype's own k-mers were found.

In a 24-sample clinical run this produced false second genotypes in 5 samples. `rl6` G2 reached a share
of 0.48 on **2 of its 29** database k-mers; both k-mers are present in that sample's own assembled
consensus, so there was no second strain. Two samples were flagged "likely mixed infection" (#237) on
such calls alone, and `rl12` G6 recurred on 2–3 k-mers of 177 in 9 of 24 samples.

The k-mer coverage floors of #254 (`min_kmer_coverage` 0.01, `min_kmers` 2) do not catch these: the
artefacts sit at a coverage of 0.011–0.069, and genuine minors go as low as 0.015 (the 5% smoke
mixture's lowest is 0.017). Raising the floor to catch the artefacts would drop real minors first.

## Decision

Beside a gene's main call, a call is **unsupported** — dropped from the ID card and named in the log —
when **both**:

- its **reads per k-mer** is at least `unsupported_ratio` (5.0) times the main call's; and
- its **k-mer coverage** is at most `unsupported_coverage` (0.10).

Dropping a call recomputes the gene's shares, so what is left can read 1.00 on a fraction of its
genotype. Where it rests on less than `weak_survivor_coverage` (0.50) of its own k-mers, the sample gets
a **thin evidence** warning.

## Why

**Why a ratio and not a floor.** The artefact isn't "few k-mers" — it's reads piled onto few k-mers. The
measure that separates them is reads per k-mer, relative to the gene's main call, which stands in for
how deeply this sample was sequenced. Among the calls the rule can reach (coverage at or under 0.10),
genuine minors reach 3.4× the main call's and the artefacts start at 7.8×. No single coverage or k-mer
floor has any margin at all: artefacts occupy 2–3 matched k-mers and the lowest genuine minor has 4.

**Why both conditions.** A genotype with very few k-mers in the database shows a high reads per k-mer
whenever it is genuinely present. `ul73` G4C has **one** k-mer in the shipped database, giving it 54
reads per k-mer, 19.8× the main call's — and three samples' consensus genomes confirm G4C is their true
`ul73` genotype, with every other `ul73` genotype absent. The ratio alone would delete correct calls;
coverage tells the two apart, G4C being at 1.00.

**Why share is the reference and not k-mer count.** "Most matched k-mers" disagrees with share on 23 of
76 multi-genotype genes. In one sample's `ul74` it would pick G5 — 163 k-mers but 1% of the reads — and
then condemn the true dominant G1A at ~105×, deleting the right answer. "Highest coverage" picks `ul73`
G4C at 1 of 1. Share is the only reference that survives these cases.

**What was rejected.** Raising #254's floors (cannot separate, see Context). Editing the k-mer database:
tested and ruled out — all 116 genotype entries were checked against Merlin with zero cross-genotype
k-mers, `rl6` G2's k-mers are untouched by the existing filtering and absent from `ambiguousKmers.txt`,
and both sit in one 18 bp locus that is genuinely part of G2. The database is specific; the inference
from a match was the problem. Removing the `min(min_kmers, db_kmers)` exemption that lets a one-k-mer
genotype be called: simulated, and it strips the correct `ul73` call from two samples entirely.

**Accepted trade-off.** The constants are calibrated on one clinical run of 24 samples plus the smoke
mixtures. 5.0 sits between a genuine ceiling of 3.4 and an artefact floor of 7.8 — a margin of about
1.5× each way, which is not large. A real minor strain whose k-mers happen to fall in a deeply covered
patch, and which is both thin and concentrated, would be dropped. The thin evidence warning exists so
that the sample is not silently left looking more certain than it is.

## Consequences

- Genotyping at 5.0 / 0.10 drops 6 calls across 5 samples of the clinical run and no genuine call; the
  two false "likely mixed infection" flags go. One sample gains the thin evidence warning.
- The three constants are in `RunSettings` and not in the window, as #254's are: they are calibration,
  not a per-run choice.
- The rule measures a call against the gene's main call, so it never judges that call or a gene's only
  call. A gene whose sole call rests on 2 k-mers is still reported at 1.00 with nothing judging it —
  **#409**, open and not addressed here.
- The smoke mixtures (30%, 10%, 5% PAV11) remain the calibration bar for `unsupported_ratio`: every real
  minor must survive. The constants should be revisited if a mixture disagrees.

## Addendum: a gene's only call (#409, 2026-12-19)

The consequence above left a gene's only call unjudged. In the same clinical run, the three such calls below a
k-mer coverage of 0.10 (`ul20` G6 on 2 of 173 k-mers, `ul9` G2 on 3 of 132, `ul1` G8 on 29 of 339) are all in
the three samples whose reads reach only 60–78% of Merlin, against 94–99% for the other 21. Part of their
genomes was never sequenced, so a genotype there can be found on few of its k-mers whether or not it is right.
#293's average coverage couldn't show it, being over the positions reads reach: one of the three read 58-fold.

So #409 does not judge the call. The sample gets a **low breadth** warning below 85% of Merlin
(`RunSettings.min_breadth`), and each genotype's log line gives its k-mers found out of the database's, so a
share of 1.00 on 3 of 132 can be seen. A lone call on few k-mers in a sample that reaches the whole genome is
still unjudged: none occurs in this run (the weakest there are on 12–84 k-mers, at 0.19–0.32), so nothing
calibrates a rule. Thinned single-strain samples of known genotype would; until then, such calls are visible in
the log only.
