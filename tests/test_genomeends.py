"""Missing genome ends are reported (#116): src/scripts/utils/genomeends.py.

When no assembly reads cover a stretch at a genome end, the assembly simply starts (or ends) later:
the genome is shorter than the reference and nothing said so. Stage 6 now checks the delivered
genome against Merlin. Several unique Merlin stretches (anchors) per end, reaching ~10 kb inwards
from the terminal repeat, are matched with tolerance; the outermost one found gives how much
shorter that end is than Merlin's (the shortfall). Per end: complete (shortfall up to 1,000 bp),
missing end (more), or could not check (no anchor matches, or the check itself failed). When no anchor
within 10 kb matches, the check looks in to 50 kb on either strand (#309): a large missing end is
measured, and an end it still can't measure gets its reason. An end more than 1,000 bp longer than
Merlin's is an overlong end (#422), usually repeat sequence run on past the terminal *a*.

The real-sequence tests run blastn from its env (toolrunner.TOOLS), so they skip where it isn't
installed; the tool-failure test uses a fake tool and runs everywhere.
"""

import os
import random
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_toolrunner import RunnerTestCase, toolrunner, REPO  # noqa: E402

sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
import genomeends  # noqa: E402

BLASTN = os.path.join(REPO, "src", toolrunner.TOOLS["blastn"][0], "bin", "blastn")
MERLIN_FASTA = os.path.join(REPO, "data", "merlinReference", "hcmv_genome.fasta")


def merlin():
    with open(MERLIN_FASTA) as fh:
        return "".join(l.strip() for l in fh if not l.startswith(">"))


def scrambled(length, seed=116):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class QuietLog:
    def record(self, *args, **kwargs):
        pass


@unittest.skipUnless(os.path.isfile(BLASTN), "blastn not installed (%s)" % BLASTN)
class RealSequence(unittest.TestCase):
    """The check on genomes built from Merlin, with the real blastn."""

    @classmethod
    def setUpClass(cls):
        cls.merlin = merlin()

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="genomeends_")
        self.addCleanup(shutil.rmtree, self.dir)
        self.runner = toolrunner.ToolRunner(REPO + "/", log=QuietLog())

    def check(self, seq):
        path = os.path.join(self.dir, "s1_genome.fasta")
        with open(path, "w") as fh:
            fh.write(">s1\n%s\n" % seq)
        five, three = genomeends.check_ends(path, self.runner)
        self.assertEqual((five.end, three.end), ("5'", "3'"))
        return five, three

    def test_merlin_itself_has_both_ends_complete(self):
        five, three = self.check(self.merlin)
        self.assertEqual(five.outcome, genomeends.COMPLETE)
        self.assertEqual(three.outcome, genomeends.COMPLETE)
        self.assertEqual(genomeends.warning_lines((five, three)), [])

    def test_an_extra_a_sequence_copy_is_natural_variation_not_a_missing_end(self):
        # Like merlinVar: the genome starts with ~578 bp of the *a* sequence Merlin has at its end.
        five, three = self.check(self.merlin[-578:] + self.merlin)
        self.assertEqual(five.outcome, genomeends.COMPLETE)
        self.assertEqual(five.shortfall, -578)
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    # #422: an end that runs on past the terminal *a* into repeat sequence (an overlong end).

    def test_c_repeat_before_the_terminal_a_is_an_overlong_5_prime_end(self):
        # S8's and S12's shape: the genome starts with Merlin's last 1,700 bp (*c* repeat, then *a*).
        five, three = self.check(self.merlin[-1700:] + self.merlin)
        self.assertEqual(five.outcome, genomeends.OVERLONG)
        self.assertEqual(five.shortfall, -1700)
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    def test_a_genome_running_on_past_its_3_prime_end_is_an_overlong_3_prime_end(self):
        five, three = self.check(self.merlin + self.merlin[:1700])
        self.assertEqual(three.outcome, genomeends.OVERLONG)
        self.assertEqual(three.shortfall, -1700)
        self.assertEqual(five.outcome, genomeends.COMPLETE)

    def test_up_to_1000_bp_longer_than_merlin_is_complete(self):
        # Published genomes other than engineered ones reach about 700 bp longer (TB40/E clone Lisa).
        five, three = self.check(self.merlin[-900:] + self.merlin)
        self.assertEqual(five.shortfall, -900)
        self.assertEqual(five.outcome, genomeends.COMPLETE)

    def test_a_missing_5_prime_end_is_measured_past_the_first_anchor(self):
        # The #116 case: the genome starts at Merlin 2,501, beyond the first two anchors.
        five, three = self.check(self.merlin[2500:])
        self.assertEqual(five.outcome, genomeends.MISSING)
        self.assertEqual(five.shortfall, 2500)
        self.assertEqual(five.reference_position, 2501)
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    def test_a_missing_3_prime_end_over_the_threshold(self):
        five, three = self.check(self.merlin[:-1500])
        self.assertEqual(three.outcome, genomeends.MISSING)
        self.assertEqual(three.shortfall, 1500)
        self.assertEqual(three.reference_position, len(self.merlin) - 1500)
        self.assertEqual(five.outcome, genomeends.COMPLETE)

    def test_a_shortfall_under_the_threshold_is_complete(self):
        five, three = self.check(self.merlin[:-800])
        self.assertEqual(three.shortfall, 800)
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    def test_no_anchor_matching_is_could_not_check_not_a_missing_end(self):
        # A divergent end (e.g. Towne's 3' end): every 5' anchor (Merlin 1,325-11,324) is replaced. The
        # deeper search (#309) finds Merlin again further in, with about the right length before it.
        five, three = self.check(scrambled(12000) + self.merlin[12000:])
        self.assertEqual(five.outcome, genomeends.UNCHECKED)
        self.assertIsNone(five.shortfall)
        self.assertEqual(five.reason, "about the expected length, but its first 12 kb or so doesn't match the reference")
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    # #309: when the 10 kb check finds no anchor, the check looks in to 50 kb, on either strand.

    def test_a_large_missing_3_prime_end_is_measured(self):
        # The #309 case: about 15 kb gone, more than the first check reaches.
        five, three = self.check(self.merlin[:-15000])
        self.assertEqual(three.outcome, genomeends.MISSING)
        self.assertEqual(three.shortfall, 15000)
        self.assertEqual(three.reference_position, len(self.merlin) - 15000)
        self.assertEqual(five.outcome, genomeends.COMPLETE)
        self.assertEqual(genomeends.summary_warnings((five, three)), ["3' missing end, about 15,000 bp"])

    def test_a_longer_end_that_doesnt_match_is_not_called_the_expected_length(self):
        # #422: every 10 kb anchor gone and 14.2 kb unlike Merlin in their place; the deep search finds Merlin
        # 11,826 on, so the end is about 2.7 kb longer than Merlin's. Not a diagnosable overlong end.
        five, three = self.check(scrambled(14200) + self.merlin[11500:])
        self.assertEqual(five.outcome, genomeends.UNCHECKED)
        self.assertIsNone(five.shortfall)
        self.assertEqual(five.reason, "about 3 kb longer than expected, and its first 15 kb or so doesn't match "
                                      "the reference")
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    def test_a_large_missing_5_prime_end_is_measured(self):
        five, three = self.check(self.merlin[15000:])
        self.assertEqual(five.outcome, genomeends.MISSING)
        self.assertEqual(five.shortfall, 15000)
        self.assertEqual(five.reference_position, 15001)
        self.assertEqual(three.outcome, genomeends.COMPLETE)

    def test_a_scrambled_3_prime_end_of_the_right_length_is_unlike_the_reference(self):
        five, three = self.check(self.merlin[:-14000] + scrambled(14000))
        self.assertEqual(three.outcome, genomeends.UNCHECKED)
        self.assertIsNone(three.shortfall)
        self.assertEqual(three.reason, "about the expected length, but its last 14 kb or so doesn't match the reference")
        self.assertEqual(five.outcome, genomeends.COMPLETE)

    def test_a_flipped_end_is_arranged_differently(self):
        # The last 20 kb reversed and complemented, as in genomes with an inverted segment.
        five, three = self.check(self.merlin[:-20000] + reverse_complement(self.merlin[-20000:]))
        self.assertEqual(three.outcome, genomeends.UNCHECKED)
        self.assertIsNone(three.shortfall)
        self.assertEqual(three.reason, "this part of the genome is arranged differently from the reference")
        self.assertEqual(five.outcome, genomeends.COMPLETE)

    def test_nothing_matching_within_50_kb_is_no_anchor(self):
        five, three = self.check(scrambled(55000) + self.merlin[55000:])
        self.assertEqual(five.outcome, genomeends.UNCHECKED)
        self.assertEqual(five.reason, "no reference anchor found within 50 kb of the end")
        self.assertEqual(three.outcome, genomeends.COMPLETE)
        self.assertEqual(genomeends.summary_warnings((five, three)), ["5' end not checked"])


class WarningBlock(unittest.TestCase):
    """What logFile.log gets: its own WARNING block, apart from stage 5's gap warning (#116)."""

    def test_both_ends_complete_writes_nothing(self):
        checks = (genomeends.EndCheck("5'", genomeends.COMPLETE, 0, 1, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertEqual(genomeends.warning_lines(checks), [])

    def test_a_missing_end_and_an_unchecked_end(self):
        checks = (genomeends.EndCheck("5'", genomeends.MISSING, 2509, 2510, None),
                  genomeends.EndCheck("3'", genomeends.UNCHECKED, None, None,
                                      "no reference anchor found within 10 kb of the end"))
        self.assertEqual(genomeends.warning_lines(checks), [
            "WARNING! Genome ends unlike the reference (Merlin):\n",
            "5' end: missing end, about 2,500 bp (genome starts at Merlin ~2,510)\n",
            "3' end: could not check (no reference anchor found within 10 kb of the end)\n"])

    def test_a_missing_3_prime_end_says_where_the_genome_ends(self):
        checks = (genomeends.EndCheck("5'", genomeends.COMPLETE, 12, 13, None),
                  genomeends.EndCheck("3'", genomeends.MISSING, 1500, 234146, None))
        self.assertEqual(genomeends.warning_lines(checks)[1:], [
            "3' end: missing end, about 1,500 bp (genome ends at Merlin ~234,150)\n"])

    # #422: an overlong end. No Merlin position (it would be negative, or past Merlin's end).

    def test_an_overlong_5_prime_end_names_the_likely_c_repeat(self):
        checks = (genomeends.EndCheck("5'", genomeends.OVERLONG, -1656, -1655, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertEqual(genomeends.warning_lines(checks), [
            "WARNING! Genome ends unlike the reference (Merlin):\n",
            "5' end: overlong end, about 1,700 bp before Merlin's start (often c repeat before the terminal a, "
            "which belongs inside the genome; check before submitting)\n"])

    def test_an_overlong_3_prime_end_names_the_likely_b_repeat(self):
        # Past the 3' *a*, both paths lead into *b*: the next genome copy's TRL, and the internal
        # *b′-a′-c′* junction read backwards.
        checks = (genomeends.EndCheck("5'", genomeends.COMPLETE, 12, 13, None),
                  genomeends.EndCheck("3'", genomeends.OVERLONG, -1240, 236886, None))
        self.assertEqual(genomeends.warning_lines(checks)[1:], [
            "3' end: overlong end, about 1,200 bp after Merlin's end (often b repeat after the terminal a, "
            "which belongs inside the genome; check before submitting)\n"])

    def test_over_3000_bp_is_more_than_the_terminal_repeat_can_account_for(self):
        # Merlin's TRS (*c* + *a*) is 2,538 bp; the published BAC clones, opened elsewhere, measure ~31 kb.
        checks = (genomeends.EndCheck("5'", genomeends.OVERLONG, -30784, -30783, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertEqual(genomeends.warning_lines(checks)[1:], [
            "5' end: overlong end, about 30,800 bp before Merlin's start (more than the terminal repeat can "
            "account for; the genome may be arranged differently from the reference there)\n"])

    def test_3000_bp_still_names_the_repeat(self):
        checks = (genomeends.EndCheck("5'", genomeends.OVERLONG, -3000, -2999, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertIn("often c repeat", genomeends.warning_lines(checks)[1])


class SummaryWarnings(unittest.TestCase):
    """What the batch summary gets for each end that isn't complete (#123)."""

    def test_both_ends_complete_give_no_warning(self):
        checks = (genomeends.EndCheck("5'", genomeends.COMPLETE, 0, 1, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertEqual(genomeends.summary_warnings(checks), [])

    def test_a_missing_end_with_its_size_and_an_end_not_checked(self):
        checks = (genomeends.EndCheck("5'", genomeends.MISSING, 2509, 2510, None),
                  genomeends.EndCheck("3'", genomeends.UNCHECKED, None, None, "blastn exited 2"))
        self.assertEqual(genomeends.summary_warnings(checks),
                         ["5' missing end, about 2,500 bp", "3' end not checked"])

    def test_a_missing_3_prime_end(self):
        checks = (genomeends.EndCheck("5'", genomeends.COMPLETE, 12, 13, None),
                  genomeends.EndCheck("3'", genomeends.MISSING, 1500, 234146, None))
        self.assertEqual(genomeends.summary_warnings(checks), ["3' missing end, about 1,500 bp"])

    def test_an_overlong_end_with_its_size(self):
        # #422: S12's measure. Rounded as a missing end's is.
        checks = (genomeends.EndCheck("5'", genomeends.OVERLONG, -1656, -1655, None),
                  genomeends.EndCheck("3'", genomeends.COMPLETE, -40, 235686, None))
        self.assertEqual(genomeends.summary_warnings(checks), ["5' overlong end, about 1,700 bp"])


class StageSixWiring(unittest.TestCase):
    """Stage 6 checks the genome it has just delivered and writes the block to logFile.log.

    Source-level: stage 6 needs the whole toolchain. Since #14 it's in the headless pipeline, which
    delivers the genome to the batch folder. The end-to-end check is the --missing-end smoke run."""

    DELIVER = 'shutil.copy(projectName+"_genome.fasta_con.fasta", batch_dir+"/"+projectName+"_genome.fasta")'
    CHECK = 'genomeends.check_ends(batch_dir+"/"+projectName+"_genome.fasta", runner)'

    def setUp(self):
        with open(os.path.join(REPO, "src", "scripts", "utils", "assemblypipeline.py")) as fh:
            self.src = fh.read()

    def test_the_delivered_genome_is_checked_right_after_delivery(self):
        self.assertIn("import genomeends", self.src)
        self.assertEqual(self.src.count(self.CHECK), 1)
        deliver = self.src.index(self.DELIVER)
        check = self.src.index(self.CHECK)
        self.assertLess(deliver, check)
        self.assertLess(check, self.src.index("Second consensus calling ended at", deliver))

    def test_the_delivered_genome_is_the_samples_result(self):
        # #14: SampleResult.genome is the genome this run delivered, set as it's delivered.
        deliver = self.src.index(self.DELIVER)
        self.assertIn('ctx.genome = batch_dir+"/"+projectName+"_genome.fasta"',
                      self.src[deliver:self.src.index(self.CHECK)])

    def test_the_warning_block_goes_to_the_sample_log(self):
        check = self.src.index(self.CHECK)
        after = self.src[check:self.src.index("Second consensus calling ended at", check)]
        self.assertIn("genomeends.warning_lines(", self.src[check - 200:check + 200])
        self.assertIn("logFile.write(", after)

    def test_the_ends_go_to_the_batch_summary_too(self):
        # #123: the same checks give the summary's warnings, added as the block is written
        check = self.src.index(self.CHECK)
        after = self.src[check:self.src.index("Second consensus calling ended at", check)]
        self.assertIn("ctx.warnings += genomeends.summary_warnings(endChecks)", after)


class CheckFailureIsBestEffort(RunnerTestCase):
    """The genome is already delivered: a check that can't run reports both ends as could not
    check, and the sample still completes (#116 decision 6)."""

    def test_a_failing_tool_gives_could_not_check_for_both_ends_without_raising(self):
        os.symlink(os.path.join(REPO, "data"), os.path.join(self.inst.root, "data"))
        self.inst.tool("condaTools", "blastn", 'echo "BLAST engine error: out of memory" >&2; exit 3')
        genome = os.path.join(self.work, "s1_genome.fasta")
        with open(genome, "w") as fh:
            fh.write(">s1\nACGT\n")
        runner = toolrunner.ToolRunner(self.inst.dir, tools={"blastn": ("condaTools", "blastn")}, log=QuietLog())
        five, three = genomeends.check_ends(genome, runner)
        for check in (five, three):
            self.assertEqual(check.outcome, genomeends.UNCHECKED)
            self.assertIsNone(check.shortfall)
            self.assertIn("the end check failed", check.reason)
            self.assertIn("blastn", check.reason)


if __name__ == "__main__":
    unittest.main()
