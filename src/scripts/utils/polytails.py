"""Poly-G/C tails off SNP calling's reads (#337), in place of trimPolyN.py.

A two-colour sequencer (NextSeq, NovaSeq) calls a base where it saw no signal as a high-quality G, so a read
can end in a run of Gs that aren't the sample's sequence: a poly-G tail. Aligned, they are mismatches that
can be called as low-frequency SNPs. C tails are removed the same way.

A tail is the longest stretch at a read's 3' end, of at least MIN_TAIL bases, in which at least 90% are G
(or at least 90% are C), and which starts with that base. Only the tail is cut: trimPolyN.py cut 40 bases
off every read, so reads under 120 bases gave no SNPs at all. A pair with a read under MIN_LENGTH bases
afterwards is removed, prinseq's limit in the step before.
"""

from dataclasses import dataclass

MIN_TAIL = 10
SHARE = 9, 10   # at least 9 bases in 10: kept as whole numbers, as 1 - 0.9 isn't exactly 0.1
MIN_LENGTH = 80


def tail_length(seq, bases="GC"):
    """How many bases at the end of `seq` are a poly-G or poly-C tail (or only a tail of `bases`): 0 if none."""
    best = 0
    for base in bases:
        same = 0
        for length in range(1, len(seq) + 1):
            if seq[-length] == base:
                same += 1
                if length >= MIN_TAIL and same * SHARE[1] >= SHARE[0] * length:
                    best = max(best, length)
            # Each longer stretch adds at most one base like it: it can't get back to 90% once the bases
            # unlike it are more than a tenth of the whole read.
            elif (length - same) * SHARE[1] > (SHARE[1] - SHARE[0]) * len(seq):
                break
    return best


@dataclass
class Counts:
    g: int = 0               # reads whose poly-G tail was cut
    c: int = 0               # reads whose poly-C tail was cut
    pairs_removed: int = 0   # pairs with a read under MIN_LENGTH afterwards

    def line(self):
        return ("poly-G/C tails: {:,} reads trimmed ({:,} G, {:,} C), {:,} pairs left under {} bases and removed"
                .format(self.g + self.c, self.g, self.c, self.pairs_removed, MIN_LENGTH))


def _records(fh):
    while True:
        header = fh.readline()
        if not header:
            return
        seq, _, qual = fh.readline().rstrip("\n"), fh.readline(), fh.readline().rstrip("\n")
        yield header.rstrip("\n"), seq, qual


def _trim(record, counts):
    header, seq, qual = record
    cut = tail_length(seq)
    if cut:
        if seq[-cut] == "G":
            counts.g += 1
        else:
            counts.c += 1
    return header, seq[:len(seq) - cut], qual[:len(qual) - cut]


def trim_poly_tails(read1, read2, out1, out2):
    """Write the pair `read1`/`read2` to `out1`/`out2` with each read's tail cut, leaving out pairs with a
    read under MIN_LENGTH; returns the Counts. The inputs are only read."""
    counts = Counts()
    with open(read1) as in1, open(read2) as in2, open(out1, "w") as fh1, open(out2, "w") as fh2:
        for first, second in zip(_records(in1), _records(in2)):
            first, second = _trim(first, counts), _trim(second, counts)
            if len(first[1]) < MIN_LENGTH or len(second[1]) < MIN_LENGTH:
                counts.pairs_removed += 1
                continue
            fh1.write("%s\n%s\n+\n%s\n" % first)
            fh2.write("%s\n%s\n+\n%s\n" % second)
    return counts
