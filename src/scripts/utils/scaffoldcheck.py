"""Whether a scaffold holds enough of the sample's own sequence to make a genome (#407, ADR-0015).

Stage 3 orders the sample's contigs against the reference into a scaffold. Where too little of the
genome assembled, the scaffold is too short for stage 4, which cuts it into three portions by fixed
coordinates: on an 18,720 bp scaffold the middle portion ran backwards and came out empty, and
`bowtie2-build` failed with "No unambiguous stretches of characters", which tells the user nothing.

A scaffold's **known bases** are its A, C, G and T -- not N, and not another ambiguity code. They are
counted before `gapPrediction.py` fills the N blocks from published strains, so that only the sample's
own sequence counts.
"""

import re

# About 64% of Merlin. In the maintainer's 24-sample clinical run every sample that assembles holds
# 91-97% of Merlin in known bases and every one that cannot holds 18-49%, with nothing in between, so
# the floor sits in the middle of that gap (ADR-0015).
MIN_KNOWN_BASES = 150000

_NOT_KNOWN = re.compile(r"[^ACGT]")

# What ragout says when it could place none of the sample's contigs: with no block of the largest size
# its permutations file is empty, and with no block at all it reads no sequence for the target genome.
# Both mean 0 known bases (#407). Any other ragout failure stays a plain ToolError.
NOTHING_PLACED = ("Permutations file is empty",
                  "No sequences read for genome scaffolds")


class ScaffoldTooShort(ValueError):
	"""The scaffold holds too little of the sample's own sequence to build a genome from."""


def known_bases(sequence):
	"""How many of `sequence`'s bases are A, C, G or T, in either case."""
	return len(_NOT_KNOWN.sub("", sequence.upper()))


def known_bases_in(path):
	"""The known bases of every sequence in a FASTA file, added together."""
	total = 0
	with open(path) as fh:
		for line in fh:
			if not line.startswith(">"):
				total += known_bases(line.strip())
	return total


def too_short(found, minimum=MIN_KNOWN_BASES):
	"""The message for a scaffold of `found` known bases, or None if it has enough."""
	if found >= minimum:
		return None
	if found == 0:
		return ("none of the sample's contigs could be placed on the reference (a scaffold of at least "
		        "{:,} bases is needed to build an HCMV genome); usually too few reads match HCMV"
		        .format(minimum))
	return ("only {:,} bases of the scaffold come from the sample's contigs (at least {:,} are needed "
	        "to build an HCMV genome); usually too few reads match HCMV".format(found, minimum))


def contigs_too_short(found, minimum=MIN_KNOWN_BASES):
	"""The message for contigs of `found` known bases, or None if they have enough.

	For when the scaffolding step failed before a scaffold existed, so `too_short`'s wording would
	describe one that was never built (#431): the sample's own contigs are what was measured.
	"""
	if found >= minimum:
		return None
	return ("the sample's contigs hold only {:,} known bases (at least {:,} are needed to build an "
	        "HCMV genome); usually too few reads match HCMV".format(found, minimum))


def check_scaffold(path, minimum=MIN_KNOWN_BASES):
	"""Raise ScaffoldTooShort unless the scaffold at `path` holds `minimum` known bases."""
	problem = too_short(known_bases_in(path), minimum)
	if problem:
		raise ScaffoldTooShort(problem)


def nothing_placed(error):
	"""Whether a failure from the scaffolding step is ragout saying it placed no contig (#407)."""
	text = str(error) + getattr(error, "stderr_tail", "")
	return any(phrase in text for phrase in NOTHING_PLACED)
