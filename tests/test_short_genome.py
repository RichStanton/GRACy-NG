"""Stage 6 warns of a short genome: one under 90% of Merlin's length (#410).

The end check looks only 50 kb in from each end, so a genome missing most of HCMV was reported as a partial
missing end and an end "not checked": S18 of a clinical run was delivered at 96,523 bp (40% of Merlin) with
"5' missing end, about 35,300 bp; 3' end not checked". Published HCMV genomes, lab strains with known
deletions among them, are all 94% of Merlin or more, so under 90% the genome is missing sequence.
"""

import io
import os
import random
import shutil
import sys
import tempfile
import unittest
from types import SimpleNamespace

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
sys.path.insert(0, os.path.join(REPO, "tests"))

import test_lowcoverage  # noqa: E402
import test_pileupcap  # noqa: E402

assemblypipeline = test_pileupcap.assemblypipeline


@unittest.skipUnless(assemblypipeline is not None, "assemblypipeline not importable")
class ADeliveredGenome(unittest.TestCase):
    """The real stage 6 with its tools faked: bcftools delivers a genome of the length asked for."""

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="short410_")
        self.addCleanup(shutil.rmtree, self.dir)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.dir)
        os.makedirs("5_refineAssembly")
        os.makedirs("1_cleanReads")

    def stage6(self, length, warnings=()):
        """Stage 6 on a genome of `length` bases; `warnings` are those earlier stages gave."""
        genome = "".join(random.Random(410).choice("ACGT") for _ in range(length))
        with open("5_refineAssembly/finalScaffold.fasta", "w") as fh:
            fh.write(">finalScaffold\n" + genome)
        self.ctx = SimpleNamespace(stage=None, genome=None, warnings=list(warnings))
        log = io.StringIO()
        s = SimpleNamespace(
            config=SimpleNamespace(second_consensus=True, read1_to_fill=None, read2_to_fill=None), ctx=self.ctx,
            log=lambda *a: None, runner=test_lowcoverage.DeliveringRunner(genome, [30] * length), logFile=log,
            projectName="p", installationDirectory=REPO + "/", threads="1", batch_dir=self.dir)
        assemblypipeline._final_consensus(s)
        return log.getvalue()

    def test_a_genome_of_s18_s_length_says_so_first(self):
        self.stage6(96523, warnings=["13 gaps left open"])
        self.assertEqual(self.ctx.warnings[:2], ["genome 96,523 bp, 40% of Merlin's length", "13 gaps left open"])

    def test_90_percent_of_merlin_does_not_warn_and_just_under_is_not_shown_as_90(self):
        # 90% of 235,646 is 212,081.4: 212,082 bases reach it, 212,081 don't.
        self.stage6(212082)
        self.assertFalse([w for w in self.ctx.warnings if "Merlin's length" in w], self.ctx.warnings)
        self.stage6(212081)
        self.assertEqual(self.ctx.warnings[0], "genome 212,081 bp, 89% of Merlin's length")

    def test_the_log_says_so_before_the_ends_and_why_their_figures_fall_short(self):
        text = self.stage6(96523)
        block = ("WARNING! Genome much shorter than the reference (Merlin):\n"
                 "96,523 bp, 40% of Merlin's 235,646 bp (published genomes are 94% or more)\n"
                 "The end check below looks only 50 kb in from each end, so sequence missing deeper inside, "
                 "or between the ends, is not in its figures.\n")
        self.assertIn(block, text)
        self.assertLess(text.index(block), text.index("WARNING! Genome ends shorter than the reference"))

    def test_a_genome_of_ordinary_length_adds_nothing_to_the_log(self):
        self.assertNotIn("much shorter", self.stage6(235646))


if __name__ == "__main__":
    unittest.main()
