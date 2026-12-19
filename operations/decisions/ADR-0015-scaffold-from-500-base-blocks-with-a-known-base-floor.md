# ADR-0015 — Scaffold from 500-base blocks, and stop a sample below 150,000 known bases

- **Status:** proposed
- **Date:** 2026-12-19

## Context

Stage 3 scaffolds a sample's contigs against the Merlin reference with **ragout**, whose recipe took
ragout's default block sizes: 5000, 500, 100.

Ragout runs one stage per block size, and **the largest size sets the frame**. `merge_iters._merge_scaffolds`
loops over the large-scale scaffolds and only inserts smaller-scale contigs *between* contigs already in
them; it never extends a scaffold past its ends and never starts a new one. A contig shorter than 5 kb has
no 5000 bp block, so it is not in the frame and cannot be placed.

In a 24-sample clinical run this spoiled 8 samples:

- **4 failed.** Three have no contig of 5 kb at all (longest 0.9–2.6 kb), so the 5000 bp permutations file
  was empty and ragout exited. The fourth scaffolded to 18,720 bp, which broke stage 4: it cuts the
  scaffold into 1–15001, 15001–(len−10000) and (len−10000)–end, so the middle portion ran backwards and
  came out empty, and `bowtie2-build` failed with "No unambiguous stretches of characters".
- **4 completed far too short**, at 94–211 kb, with 21–119 annotation loci missing. Two of them matched
  upstream 0.4.5's output exactly, so this is long-standing.

The coverage figures in ragout's log (41.79%, 49.02%, 20.81%) are for the *smallest* block size — ragout
prints its first coverage line while inferring the phylogeny from the 100 bp blocks — so they are not a
usable signal for what failed.

## Decision

1. `genome_recepie.rcp` sets **`.blocks = 500,100`** for every sample.
2. A scaffold must hold at least **150,000 known bases** (A, C, G or T) that came from the sample's own
   contigs. Below that the sample **fails** at stage 3, with a message about the sample rather than a tool
   error. The same floor is checked at the start of stage 4, for a run with stage 3 switched off.
3. Ragout reporting that it placed no contig counts as **0 known bases** and fails the same way. Two of its
   errors mean this: `Permutations file is empty` (no block of the largest size) and `No sequences read for
   genome scaffolds` (no block of any size). Any other ragout failure stays a plain `ToolError`.

## Why

**Why drop the 5000 bp stage.** HCMV is a single ~235 kb chromosome scaffolded against a close reference,
so ragout's large blocks — which exist to resist repeats and rearrangement across diverged genomes — buy
little here, and they cost the whole frame on a fragmented assembly. Re-running ragout on all 24 samples'
real contigs, default against `500,100`: the 4 failures become 193–238 kb, the 4 short samples reach
232–245 kb, **13 good samples are identical**, and 3 differ by 46–160 bp. Nothing got worse.

A public reproduction, in the test suite: Towne cut into contigs with 3 of them ≥ 5 kb scaffolds to
**113 kb** with the default recipe and **233 kb** with `500,100`; cut with none ≥ 5 kb it **crashes** with
"Permutations file is empty" by default and scaffolds to 237 kb with `500,100`.

**Why a floor as well.** `500,100` makes the three crashers scaffold, but into 193–238 kb that is 50–81%
`N` — 41,697 to 115,936 known bases. A genome built on that would be mostly borrowed sequence, delivered
as though it were the sample's. Known bases separate cleanly: every sample that assembles holds 91–97% of
Merlin, every one that cannot holds 18–49%, and nothing falls between. 150,000 (about 64%) sits in the
middle of that gap.

**Why known bases, and why before gap filling.** Length is not the test — an 18,720 bp scaffold and a
238 kb scaffold that is 81% `N` are both unusable. The count is taken on `newFinalScaffold.fasta`, before
`gapPrediction.py` fills the N blocks from published strains, because afterwards borrowed sequence would
count as the sample's and every sample would pass.

**What was rejected.** A retry ladder (try 5000, fall back) — `500,100` is not a fallback but better for
every sample, and 13 are bit-identical. Reading ragout's coverage from its log — it is the wrong block
size, and the scaffold itself is the thing to measure. A pre-assembly enrichment or coverage cutoff — the
sample that scaffolded to 18,720 bp is among the four lowest-enrichment samples in the run and now
assembles correctly, so a cutoff would have thrown away a good genome; a failure costs about 5 minutes of
stages 1–2, and reads filtering and genotyping already warn about a thin sample.

**Accepted trade-off.** Giving up the 5000 bp stage gives up ragout's protection against placing a contig
across a repeat. For HCMV against Merlin that risk is small, and the consensus stages re-derive every base
from the sample's own reads; but a sample with a genuine large rearrangement could now be scaffolded into
the reference's order more confidently than the evidence warrants. The duplicated-region warning (#278)
still reports the clearest form of that.

## Consequences

- Four samples that failed now either deliver a genome or fail with a message that says what is wrong;
  four that completed short deliver genomes of about Merlin's length.
- `ScaffoldTooShort` is a new user-visible failure, in manual chapters 6, 10 and 12.
- The smoke assembly golden is unaffected: the test dataset assembles into long contigs, so its scaffold
  is unchanged.
- The floor is calibrated on one clinical run of 24 samples. It is a cliff: a sample at 149,999 known
  bases fails and one at 150,000 goes on, and nothing in between was observed to need judging.
- **#410** covers the remaining gap: a delivered genome much shorter than Merlin is still reported only as
  a missing end, not as a short genome.
