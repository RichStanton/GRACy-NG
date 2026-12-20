"""Whether reads filtering trims a sample's poly-G tails (#417).

A two-colour sequencer (NextSeq, NovaSeq, MiSeq i100) calls a base it saw no signal for as a G, so its reads
can end in a poly-G tail that isn't the virus; a four-colour one (MiSeq) cannot, and a G run in its reads is
real. Trim Galore 2.x's own detection switches on at 0.02% of reads, which a four-colour sample reached
(#215), so GRACy decides and passes `--poly_g` or `--no_poly_g`: `--poly_g` forces trimming, so Trim
Galore's own rule never gets a say.
"""

import itertools
import re
from collections import namedtuple

import polytails

# trim: whether to pass --poly_g; reason: what decided it, for the sample's log.
Decision = namedtuple("Decision", "trim reason")

# Instruments we hold read data for, matched in full on the first field of the first read name.
FOUR_COLOUR = re.compile(r"M\d+")
TWO_COLOUR = re.compile(r"(NB|VH|SH)\d+")

# Any other instrument: trimmed when at least 1 in 1,000 of the first COUNTED reads of read 1 end in a poly-G
# tail. Measured on this rule, four-colour samples reach 0.033% and two-colour ones start at 0.282%.
COUNTED = 1000000
THRESHOLD = 1, 1000

_CHEMISTRY = {True: "two-colour", False: "four-colour"}


def _instrument(read1):
    """The instrument field of the file's first read name: its first word, up to the first colon."""
    with open(read1) as fh:
        words = fh.readline()[1:].split()
    return words[0].split(":")[0] if words else ""


def decide(read1, mode):
    """The Decision for the sample whose read 1 is the file `read1`: `mode` "on" or "off" decides without
    reading it; "auto" goes by the instrument, else by the count."""
    if mode in ("on", "off"):
        return Decision(mode == "on", "set to %s, not decided from the reads" % mode)
    instrument = _instrument(read1)
    for pattern, trim in ((TWO_COLOUR, True), (FOUR_COLOUR, False)):
        if pattern.fullmatch(instrument):
            return Decision(trim, "%s sample (instrument %s)" % (_CHEMISTRY[trim], instrument))
    reads, tailed = _count(read1)
    trim = reads > 0 and tailed * THRESHOLD[1] >= reads * THRESHOLD[0]
    return Decision(trim, "%s sample: instrument %s not known, and %.3f%% of the first %s reads end in a poly-G "
                          "tail (%s %s%%)" % (_CHEMISTRY[trim], instrument, 100 * tailed / max(reads, 1),
                                              format(reads, ","), "at least" if trim else "under",
                                              format(100 * THRESHOLD[0] / THRESHOLD[1], "g")))


def _count(read1):
    """(reads, reads with a poly-G tail) over the first COUNTED reads of the file `read1`."""
    reads = tailed = 0
    with open(read1) as fh:
        for line in itertools.islice(fh, 1, 4 * COUNTED, 4):
            reads += 1
            tailed += polytails.tail_length(line.rstrip("\n"), bases="G") > 0
    return reads, tailed
