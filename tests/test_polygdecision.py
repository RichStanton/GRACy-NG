"""Poly-G trimming decided per sample (#417): utils/polygdecision.py.

Reads filtering passes Trim Galore `--poly_g` or `--no_poly_g` for each sample, and GRACy decides which,
never Trim Galore's own detection (#215: at 0.02% it switched on for a four-colour MiSeq sample and cut
real G runs). In auto, the instrument named in the first read name decides where it is one we hold read
data for: `M` + digits (MiSeq) four-colour; `NB`, `VH`, `SH` + digits two-colour. Any other name falls to
a count: the share of the first 1,000,000 reads of read 1 that end in a poly-G tail (polytails.py's rule:
at least 10 bases, at least 90% G), trimmed at 0.1% or more. Measured on that rule, four-colour samples
reach 0.033% and two-colour start at 0.282%.
"""

import os
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import polygdecision  # noqa: E402

PLAIN = "ACGTTACAATACGTTACAATACGTTACAATACGTTACAATACGTTACAAT"   # 50 bases, no G tail
TAILED = PLAIN[:35] + "G" * 15                               # ends in a 15-base poly-G tail


class Reads(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def read1(self, names, tailed=0, total=1000):
        """A read 1 file of `total` reads, the first `tailed` of them with a poly-G tail; read names cycle
        through `names`, formatted with the read's number."""
        path = os.path.join(self.dir, "s_1.fastq")
        with open(path, "w") as fh:
            for i in range(total):
                seq = TAILED if i < tailed else PLAIN
                fh.write("@%s\n%s\n+\n%s\n" % (names % (i + 1), seq, "I" * len(seq)))
        return path


class TheInstrumentDecides(Reads):
    """An instrument we hold read data for decides, whatever the count would say."""

    def test_a_miseq_sample_is_not_trimmed(self):
        # 5% tailed: the count alone would trim it.
        path = self.read1("M00001:12:000000000-XXXXX:1:1101:%d:1000 1:N:0:1", tailed=50)
        self.assertFalse(polygdecision.decide(path, "auto").trim)

    def test_two_colour_instruments_are_trimmed(self):
        for name in ("VH00001:1:XXXXXXXXX:1:1101:%d:1000 1:N:0:1",
                     "NB500001:1:XXXXXXXXX:1:11101:%d:1000 1:N:0:1",
                     "SH00001:1:XXXXXXXXX:1:1101:%d:1000 1:N:0:1"):
            with self.subTest(name=name.split(":")[0]):
                path = self.read1(name)   # no tail at all: the count alone would not trim it
                self.assertTrue(polygdecision.decide(path, "auto").trim)


class AnyOtherNameIsCounted(Reads):
    """A name we hold no data for, a renamed read or MiniSeq's `MN`, is decided by the count: trimmed at
    0.1% of reads with a poly-G tail or more."""

    NAMES = ("MN01234:5:000H00000:1:11101:%d:1000 1:N:0:1",   # MiniSeq: must not pass for MiSeq
             "SRR1234567.%d",                                  # a public archive's renaming
             "read%d/1")                                       # the test datasets' kind

    def test_at_the_threshold_it_is_trimmed(self):
        for name in self.NAMES:
            with self.subTest(name=name):
                self.assertTrue(polygdecision.decide(self.read1(name, tailed=1, total=1000), "auto").trim)

    def test_below_the_threshold_it_is_not(self):
        for name in self.NAMES:
            with self.subTest(name=name):
                self.assertFalse(polygdecision.decide(self.read1(name, tailed=1, total=1001), "auto").trim)


class TheCountUsesPolytailsRule(Reads):
    """A tail is what polytails.py cuts in SNP calling: at least 10 bases, at least 90% G. Only G tails count:
    a C tail on read 1's 3' end is not the no-signal artefact."""

    def tails_counted(self, tail):
        """Whether one read in 1,000 ending in `tail` is trimmed: i.e. whether that tail counted."""
        path = os.path.join(self.dir, "s_1.fastq")
        with open(path, "w") as fh:
            for i in range(1000):
                seq = PLAIN[:50 - len(tail)] + tail if i == 0 else PLAIN
                fh.write("@read%d/1\n%s\n+\n%s\n" % (i, seq, "I" * len(seq)))
        return polygdecision.decide(path, "auto").trim

    def test_ten_bases_at_ninety_percent_g_count(self):
        self.assertTrue(self.tails_counted("G" * 10))
        self.assertTrue(self.tails_counted("GGGGGTGGGG"))

    def test_shorter_or_mixed_runs_do_not(self):
        self.assertFalse(self.tails_counted("A" + "G" * 9))
        self.assertFalse(self.tails_counted("GGGGTTGGGG"))

    def test_a_c_tail_does_not(self):
        self.assertFalse(self.tails_counted("C" * 15))

    def test_only_the_first_reads_are_counted(self):
        # With the limit at 1,000, the 1,000 untailed reads decide; the tailed ones after them aren't read.
        path = os.path.join(self.dir, "s_1.fastq")
        with open(path, "w") as fh:
            for i in range(2000):
                seq = PLAIN if i < 1000 else TAILED
                fh.write("@read%d/1\n%s\n+\n%s\n" % (i, seq, "I" * len(seq)))
        limit = polygdecision.COUNTED
        self.addCleanup(setattr, polygdecision, "COUNTED", limit)
        polygdecision.COUNTED = 1000
        self.assertFalse(polygdecision.decide(path, "auto").trim)

    def test_a_file_with_no_reads_is_not_trimmed(self):
        path = os.path.join(self.dir, "s_1.fastq")
        open(path, "w").close()
        self.assertFalse(polygdecision.decide(path, "auto").trim)


class ForcedOnOrOff(Reads):
    """The setting's escape hatch: on or off decides, and the reads aren't even opened."""

    def test_forced(self):
        missing = os.path.join(self.dir, "not_there_1.fastq")
        for mode, trim in (("on", True), ("off", False)):
            with self.subTest(mode=mode):
                decision = polygdecision.decide(missing, mode)
                self.assertEqual(decision.trim, trim)
                self.assertEqual(decision.reason, "set to %s, not decided from the reads" % mode)


class TheReasonGivesTheEvidence(Reads):
    """The sample's log line says what decided, without Trim Galore's report."""

    def test_by_instrument(self):
        self.assertEqual(polygdecision.decide(self.read1("VH00001:330:X:1:1101:%d:1000 1:N:0:1"), "auto").reason,
                         "two-colour sample (instrument VH00001)")
        self.assertEqual(polygdecision.decide(self.read1("M00001:12:X:1:1101:%d:1000 1:N:0:1"), "auto").reason,
                         "four-colour sample (instrument M00001)")

    def test_the_instrument_is_the_read_names_first_word(self):
        # A public archive's renaming keeps the original name after a space: still the count, named by the first.
        reason = polygdecision.decide(self.read1("SRR1234567.%d VH00001:330:X:1:1101:1:1000 length=50"), "auto").reason
        self.assertTrue(reason.startswith("four-colour sample: instrument SRR1234567.1 not known, "), reason)

    def test_by_count(self):
        self.assertEqual(polygdecision.decide(self.read1("MN01234:5:X:1:1101:%d:1000 1:N:0:1", tailed=33), "auto").reason,
                         "two-colour sample: instrument MN01234 not known, and 3.300% of the first 1,000 reads "
                         "end in a poly-G tail (at least 0.1%)")
        self.assertEqual(polygdecision.decide(self.read1("read%d/1", tailed=0), "auto").reason,
                         "four-colour sample: instrument read1/1 not known, and 0.000% of the first 1,000 reads "
                         "end in a poly-G tail (under 0.1%)")


if __name__ == "__main__":
    unittest.main()
