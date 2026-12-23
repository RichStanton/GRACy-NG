# ADR-0015 — Scaffold from 500-base blocks, and stop a sample below 150,000 known bases

- **Status:** accepted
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

## Addendum — 2026-12-23: the floor also judges the contigs, when no scaffold gets built (#431)

Decision 2 states the floor as a property of a scaffold, and decision 3 adds ragout placing no contig as
0 known bases. Both assume the scaffolding step ran. It may instead **fail before any scaffold exists**:
`createCenterScaffold.py` assembles the reads that map to Merlin 190,000–200,000 before ragout runs, and on a
sample with almost no HCMV that centre read set is too thin for SPAdes, which aborts with `Invalid kmer
coverage histogram` rather than returning an empty assembly. The user then reads a C++ stack trace where
decision 2 promises a sentence.

So when the scaffolding step fails for any reason other than decision 3's two ragout phrases, the **same
150,000 floor is applied to the sample's contigs** (`2_spadesAssembly/scaffolds.fasta`, what stage 3 scaffolds
from). Below it the sample fails as too thin, with its own sentence — the contigs hold so many known bases,
not "the scaffold" — and at or above it the tool's failure is re-raised untouched. The floor needs no
recalibration: in the maintainer's Dec2025 run of 16 samples the same separation appears in the contigs as
ADR-0015 found in the scaffolds — the 14 samples that deliver a genome hold 231,068–250,357 known bases, and
the two that fail hold 1,861 and 4,319.

**Why measure the evidence instead of reading the tool's message.** Matching `Invalid kmer coverage histogram`
would work only until SPAdes rewords it or a thin sample finds another way to abort; #298 had already added one
such phrase for running out of memory. The sample's own contigs answer the question the message only hints at.

**Accepted trade-off.** The final scaffold also carries a piece from the centre assembly, up to the 10,000 bases
of that window, which the contigs do not contain. So contigs under the floor do not *prove* a scaffold under it:
in a band of at most ~10 kb below the floor, a genuine tool fault could be reported as a thin sample. The sample
has already failed by the time this is measured, so the cost is a less accurate explanation, never a lost genome,
and the tool's own error stays in `tools.log`. The measured run has nothing between 4,319 and 231,068.
