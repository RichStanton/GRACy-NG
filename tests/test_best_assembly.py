"""#427: getBestAssembly.py crashed (IndexError) when a SPAdes run gave a single scaffold, and an empty
scaffolds.fasta crashed it too. Each run's scaffolds are now read once (SeqIO); a run that leaves none
counts as a failed run, "no scaffolds". Found on S4 in the 1.0.1 clinical run: its smallest subsample
in pass 2 gave one 394-base scaffold.

The real script, with SPAdes and seqtk stood in (test_assembly_limits.SpadesCase).
"""
import os
import sys
import unittest

TESTS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TESTS)
import test_assembly_limits as limits  # noqa: E402
import assemblylimits  # noqa: E402  (on the path test_assembly_limits gives)

# The stand-in SPAdes, which can also end well with one scaffold, an empty scaffolds.fasta or none, for
# the subsample sizes in $ONE_SIZES, $EMPTY_SIZES or $NONE_SIZES.
SHAPES = limits.SPADES.replace('printf ">NODE_1', r'''case " $ONE_SIZES " in *" $size "*) printf ">NODE_1_length_394\nACGT\nAC\n" > "$out/scaffolds.fasta"; exit 0;; esac
case " $EMPTY_SIZES " in *" $size "*) : > "$out/scaffolds.fasta"; exit 0;; esac
case " $NONE_SIZES " in *" $size "*) exit 0;; esac
printf ">NODE_1''')


class Shapes(limits.SpadesCase):

    best, failures = limits.Stage2.best, limits.Stage2.failures

    def setUp(self):
        super().setUp()
        self.tool("condaSpades", "python", SHAPES % (self.calls, limits.NORMAL_LOG.replace("\n", "\\n"),
                                                     limits.OUT_OF_MEMORY))
        self.shapes()

    def shapes(self, one="", empty="", none=""):
        for name, value in (("ONE_SIZES", one), ("EMPTY_SIZES", empty), ("NONE_SIZES", none)):
            os.environ[name] = value
            self.addCleanup(os.environ.pop, name, None)

    def statistics(self):
        with open(os.path.join(self.work, "stats.txt")) as fh:
            return [line.rstrip("\n").split("\t") for line in fh]

    def test_a_run_with_one_scaffold_is_measured_and_competes(self):
        self.shapes(one="5")
        proc = self.best()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn(["1", "5", "6", "6", "0"], self.statistics())
        self.assertEqual(self.failures(), (10, []))

    def test_one_that_leaves_an_empty_file_or_none_has_failed(self):
        self.shapes(empty="15", none="25")
        proc = self.best()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.failures(), (10, [
            assemblylimits.SpadesFailure(15, 1, assemblylimits.NO_SCAFFOLDS),
            assemblylimits.SpadesFailure(25, 1, assemblylimits.NO_SCAFFOLDS),
            assemblylimits.SpadesFailure(15, 2, assemblylimits.NO_SCAFFOLDS),
            assemblylimits.SpadesFailure(25, 2, assemblylimits.NO_SCAFFOLDS)]))
        self.assertEqual(len(self.statistics()), 1 + 6)

    def test_when_no_run_leaves_scaffolds_it_says_so(self):
        self.shapes(empty="5 15 25", none="35 45")
        proc = self.best()
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("SPAdes produced no assembly for any subsample", proc.stderr.strip().splitlines()[-1])

    def test_the_statistics_are_the_scaffolds_own(self):
        # >NODE_1 ACGTNNACGT, >NODE_2 ACG: the longest is 10 bases (newlines and the next header aren't),
        # the N50 10, and 2 N (the headers' N aren't)
        proc = self.best()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = self.statistics()
        self.assertEqual(rows[0], ["RunNumber", "SubSampledReads", "N50", "LongestScaffold", "N"])
        self.assertEqual(rows[1], ["0", "5", "10", "10", "2"])

    def test_the_best_is_the_one_with_the_highest_n50(self):
        self.shapes(one="5 15 25 35")   # 45 has the usual scaffolds, N50 10 against 6
        proc = self.best()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("The best assembly for N50 is in  ./outputSpades_45_0/scaffolds.fasta", proc.stdout)


if __name__ == "__main__":
    unittest.main()
