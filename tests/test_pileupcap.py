"""Where coverage reaches assembly's mpileup cap (src/scripts/utils/pileupcap.py), #208.

#208 raised the cap from 250 to 8000 reads per position. Past the cap varscan counts at most 8000
reads, so a consensus stage writes one line to `logFile.log` saying how many positions reached it: a
log line, not a batch-summary Warning, since 8000 reads is plenty for a confident call. Tested on
small pileup files; the column read is mpileup's 4th, the depth.
"""

import os
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import pileupcap  # noqa: E402


def pileup_line(pos, depth):
    return "finalScaffold\t%d\tA\t%d\t%s\t%s\n" % (pos, depth, "." * min(depth, 5), "I" * min(depth, 5))


class PositionsAtCap(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def pileup(self, depths):
        path = os.path.join(self.dir, "pileup.txt")
        with open(path, "w") as fh:
            for pos, depth in enumerate(depths, 1):
                fh.write(pileup_line(pos, depth))
        return path

    def test_counts_positions_at_or_over_the_cap(self):
        # At or over: counted with >=, in case mpileup ever reports a position past its cap.
        self.assertEqual(pileupcap.positions_at_cap(self.pileup([10, 7999, 8000, 8003, 250, 9000])), 3)


class CapLine(unittest.TestCase):
    """The logFile.log line, worded as decided on #208."""

    def test_several_positions(self):
        self.assertEqual(pileupcap.cap_line(1234),
                         "Coverage reaches 8000 reads (the mpileup cap) at 1234 positions; varscan counted at most 8000 there\n")

    def test_one_position(self):
        self.assertEqual(pileupcap.cap_line(1),
                         "Coverage reaches 8000 reads (the mpileup cap) at 1 position; varscan counted at most 8000 there\n")

    def test_no_line_when_nothing_reaches_the_cap(self):
        self.assertEqual(pileupcap.cap_line(0), "")



try:
    import assemblypipeline
    _IMPORT_ERR = None
except Exception as exc:  # Biopython absent
    assemblypipeline, _IMPORT_ERR = None, exc


class FakeRunner:
    """Runs nothing: writes each call's stdout file, with `depths` as mpileup's pileup."""

    installation_directory = "/install/"

    def __init__(self, depths, genome_depths=None):
        self.depths = depths
        self.genome_depths = depths if genome_depths is None else genome_depths   # stage 6's whole-genome pileup

    def run(self, tool, *args, stdout=None, **kwargs):
        if stdout:
            with open(stdout, "w") as fh:
                if tool == "samtools" and args[0] == "mpileup":
                    reference = args[args.index("-f") + 1]
                    depths = self.genome_depths if reference.endswith("_genome.fasta") else self.depths
                    fh.writelines(pileup_line(pos, d) for pos, d in enumerate(depths, 1))
        return ""   # no captured output, as the real runner gives it

    def run_best_effort(self, *args, **kwargs):
        return True

    def argv(self, tool):
        return [tool]


@unittest.skipUnless(assemblypipeline is not None, "assemblypipeline not importable: %s" % _IMPORT_ERR)
class ConsensusPortionCountsTheCap(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.cwd = os.getcwd()
        self.addCleanup(os.chdir, self.cwd)
        os.chdir(self.dir)

    def portion(self, depths):
        return assemblypipeline.consensusPortion(FakeRunner(depths), "/install/", "1", lambda *a: None,
                                                 "1", "15001", "first", "a.vcf", "a_filtered.vcf")

    def test_returns_the_positions_at_the_cap(self):
        self.assertEqual(self.portion([100, 8000, 8000, 12]), 2)

    def test_returns_0_below_it(self):
        self.assertEqual(self.portion([100, 7999]), 0)


@unittest.skipUnless(assemblypipeline is not None, "assemblypipeline not importable: %s" % _IMPORT_ERR)
class FirstConsensusLogsTheCap(unittest.TestCase):
    """Stage 4 runs its three portions (disjoint pieces of the genome) and writes one line with
    their total."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.dir)
        os.makedirs("3_scaffoldsOrientation")
        with open("3_scaffoldsOrientation/finalScaffold.fasta", "w") as fh:
            # About Merlin's length: stage 4 refuses a scaffold under 150,000 known bases (#407)
            fh.write(">finalScaffold\n" + "A" * 235000 + "\n")

    def stage4(self, depths):
        import io
        from types import SimpleNamespace
        log = io.StringIO()
        s = SimpleNamespace(config=SimpleNamespace(first_consensus=True), ctx=SimpleNamespace(stage=None),
                            log=lambda *a: None, runner=FakeRunner(depths), logFile=log, projectName="p",
                            installationDirectory=REPO + "/", threads="1")
        assemblypipeline._first_consensus(s)
        return log.getvalue()

    def test_writes_the_total_over_its_portions(self):
        text = self.stage4([8000, 8000, 5])   # 2 positions in each of 3 portions
        self.assertIn(pileupcap.cap_line(6), text)
        self.assertLess(text.index(pileupcap.cap_line(6)), text.index("First consensus calling ended"))

    def test_writes_nothing_below_the_cap(self):
        self.assertNotIn("mpileup cap", self.stage4([7999, 5]))


@unittest.skipUnless(assemblypipeline is not None, "assemblypipeline not importable: %s" % _IMPORT_ERR)
class FinalConsensusLogsTheCap(unittest.TestCase):
    """Stage 6 piles up twice over the same genome, by portions and then whole, so it writes one line
    with the larger count, not their sum."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.dir)
        os.makedirs("5_refineAssembly")
        os.makedirs("1_cleanReads")
        with open("5_refineAssembly/finalScaffold.fasta", "w") as fh:
            fh.write(">finalScaffold\n" + "A" * 30000 + "\n")

    def stage6(self, depths, genome_depths):
        import io
        from types import SimpleNamespace
        log = io.StringIO()
        config = SimpleNamespace(second_consensus=True, read1_to_fill=None, read2_to_fill=None)
        s = SimpleNamespace(config=config, ctx=SimpleNamespace(stage=None, genome=None, warnings=[]),
                            log=lambda *a: None, runner=FakeRunner(depths, genome_depths), logFile=log,
                            projectName="p", installationDirectory=REPO + "/", threads="1", batch_dir=self.dir)
        assemblypipeline._final_consensus(s)
        return log.getvalue()

    def test_the_portions_count_when_larger(self):
        text = self.stage6([8000, 8000, 5], [8000, 5])   # 6 over the portions, 1 over the whole genome
        self.assertIn(pileupcap.cap_line(6), text)
        self.assertEqual(text.count("mpileup cap"), 1)
        self.assertLess(text.index(pileupcap.cap_line(6)), text.index("Second consensus calling ended"))

    def test_the_whole_genome_count_when_larger(self):
        text = self.stage6([5], [8000] * 5)
        self.assertIn(pileupcap.cap_line(5), text)
        self.assertEqual(text.count("mpileup cap"), 1)

    def test_writes_nothing_below_the_cap(self):
        self.assertNotIn("mpileup cap", self.stage6([7999], [7999]))


if __name__ == "__main__":
    unittest.main()
