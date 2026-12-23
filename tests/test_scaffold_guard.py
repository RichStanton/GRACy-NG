"""Assembly stops a sample whose scaffold is too short to make a genome (#407).

Stage 3 orders the sample's contigs against the reference into a **scaffold**, with N blocks standing
for what lies between them. Stage 4 then cuts the scaffold into three portions; on a scaffold of
18,720 bp the middle portion ran backwards, so it was empty, and `bowtie2-build` failed with "No
unambiguous stretches of characters" -- a tool error that says nothing about the sample.

A scaffold now needs at least `MIN_KNOWN_BASES` **known bases**: A, C, G or T, so neither N nor
another ambiguity code. The count is of the sample's own sequence, taken before `gapPrediction.py`
fills the N blocks from published strains, which would otherwise count borrowed sequence as the
sample's. Below the floor the sample fails at stage 3 with a message that says what was wrong.

Why 150,000 (about 64% of Merlin): across the maintainer's 24-sample clinical run, every sample that
assembles has 91-97% of Merlin in known bases and every one that cannot has 18-49%. Nothing falls in
between, so the floor sits in the middle of that gap.
"""

import os
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import assemblyconf  # noqa: E402
import assemblypipeline  # noqa: E402
import scaffoldcheck  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_assemblypipeline import BatchFolder  # noqa: E402
from test_toolrunner import FakeInstall, toolrunner  # noqa: E402


def write_fasta(path, *sequences):
    with open(path, "w") as fh:
        for n, seq in enumerate(sequences, 1):
            fh.write(">piece_%d\n%s\n" % (n, seq))
    return path


class TheFloor(unittest.TestCase):

    def test_a_scaffold_below_the_floor_fails_and_says_what_was_wrong(self):
        path = write_fasta(os.path.join(self.dir, "newFinalScaffold.fasta"), "A" * 149999)
        with self.assertRaises(scaffoldcheck.ScaffoldTooShort) as caught:
            scaffoldcheck.check_scaffold(path)
        self.assertEqual(str(caught.exception),
                         "only 149,999 bases of the scaffold come from the sample's contigs (at least "
                         "150,000 are needed to build an HCMV genome); usually too few reads match HCMV")

    def test_exactly_the_floor_passes(self):
        path = write_fasta(os.path.join(self.dir, "s.fasta"), "ACGT" * 37500)
        self.assertIsNone(scaffoldcheck.check_scaffold(path))

    def test_n_and_other_ambiguity_codes_are_not_known_bases(self):
        # the N blocks between contigs, and IUPAC codes a consensus can carry
        self.assertEqual(scaffoldcheck.known_bases("ACGT" + "N" * 100 + "ACGT"), 8)
        self.assertEqual(scaffoldcheck.known_bases("ACGTRYSWKMBDHVN"), 4)
        self.assertEqual(scaffoldcheck.known_bases("acgtn"), 4)

    def test_the_floor_counts_every_contig_in_the_file(self):
        # stage 3's scaffold is one record, but stage 4's check runs on whatever is there
        path = write_fasta(os.path.join(self.dir, "s.fasta"), "A" * 80000, "N" * 50000, "C" * 70000)
        self.assertIsNone(scaffoldcheck.check_scaffold(path))

    def test_a_scaffold_no_contig_reached_says_nothing_could_be_placed(self):
        # ragout placed nothing: the count is 0, and "only 0 bases" would read as a different fault
        self.assertEqual(
            scaffoldcheck.too_short(0),
            "none of the sample's contigs could be placed on the reference (a scaffold of at least "
            "150,000 bases is needed to build an HCMV genome); usually too few reads match HCMV")

    def test_contigs_below_the_floor_say_so_without_mentioning_a_scaffold(self):
        # the scaffolding step failed before any scaffold existed, so there is none to describe (#431)
        self.assertEqual(
            scaffoldcheck.contigs_too_short(1861),
            "the sample's contigs hold only 1,861 known bases (at least 150,000 are needed to build an "
            "HCMV genome); usually too few reads match HCMV")

    def test_contigs_at_the_floor_are_not_too_short(self):
        self.assertIsNone(scaffoldcheck.contigs_too_short(150000))

    def test_the_floor_is_the_shipped_one(self):
        """ADR-0015: 150,000 known bases, about 64% of Merlin, in the middle of the 49-91% gap."""
        self.assertEqual(scaffoldcheck.MIN_KNOWN_BASES, 150000)

    def setUp(self):
        import tempfile
        import shutil
        self.dir = tempfile.mkdtemp(prefix="scaffold407_")
        self.addCleanup(shutil.rmtree, self.dir)


class AStageThreeScaffold(BatchFolder):
    """Stage 3 with a fake createCenterScaffold.py: whatever scaffold it writes, the guard judges it
    before gapPrediction.py fills the N blocks from published strains (#407)."""

    def setUp(self):
        super().setUp()
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        # Stage 2's contigs, and the files stage 3 copies in beside its scripts.
        os.makedirs(os.path.join(self.batch_dir, "s", "2_spadesAssembly"))
        open(os.path.join(self.batch_dir, "s", "2_spadesAssembly", "scaffolds.fasta"), "w").close()
        for rel in ("src/scripts/assembly/utils/createCenterScaffold.py",
                    "src/scripts/assembly/utils/extractSeqByRange.py",
                    "src/scripts/assembly/utils/gapPrediction.py",
                    "data/merlinReference/merlinGenome_190000_200000_f.txt"):
            os.makedirs(os.path.dirname(os.path.join(self.inst.root, rel)), exist_ok=True)
            open(os.path.join(self.inst.root, rel), "w").close()
        self.inst.tool("condaCurrent", "python", "exit 0")   # bowtie2-build runs through it (#195)
        self.inst.tool("condaCurrent", "bowtie2", "exit 0")
        self.inst.tool("condaCurrent", "samtools", "exit 0")
        # picard runs as `java -jar picard.jar` (#196): the jar must be there, and java writes the
        # metrics table that insert_size() reads by column name.
        jar = os.path.join(self.inst.root, "src", "condaCurrent", "share", "picard-3.5.0")
        os.makedirs(jar, exist_ok=True)
        open(os.path.join(jar, "picard.jar"), "w").close()
        self.inst.tool("condaCurrent", "java",
                       'printf "MEDIAN_INSERT_SIZE\\tMEAN_INSERT_SIZE\\n300\\t310\\n" > insert_size_metrics.txt')

    def scaffolding(self, known, filled=400000):   # noqa: C901
        """Run stage 3 with a createCenterScaffold.py that writes `known` known bases, and a
        gapPrediction.py that would fill the scaffold out to `filled` if it ever ran."""
        self.inst.tool("condaApp", "python",   # what runner.run("python3", ...) starts

                       'case "$1" in\n'
                       '  *createCenterScaffold.py) printf ">finalScaffold\\n%s\\n" "$(head -c %d /dev/zero | tr "\\0" A)" > newFinalScaffold.fasta;;\n'
                       '  *gapPrediction.py) printf ">filled\\n%s\\n" "$(head -c %d /dev/zero | tr "\\0" A)" > filledGenome.fasta;;\n'
                       'esac' % ("%s", known, "%s", filled))
        return assemblypipeline.assemble_batch(
            assemblyconf.load_all([self.conf("s", Reads_quality_filter="no", Denovo_assembly="no")]),
            self.settings(installation_directory=self.inst.dir), log=self.lines.append)[0]

    def contigs(self, known):
        """Give stage 2's contigs `known` known bases, the evidence #431's check measures."""
        write_fasta(os.path.join(self.batch_dir, "s", "2_spadesAssembly", "scaffolds.fasta"), "A" * known)

    def ragout_fails(self, message):
        """Run stage 3 with a createCenterScaffold.py that dies the way ragout makes it: the tool's
        error reaches the pipeline in the failed run's stderr."""
        self.inst.tool("condaApp", "python",
                       'case "$1" in\n'
                       '  *createCenterScaffold.py) echo "[17:46:41] ERROR: %s" >&2; exit 1;;\n'
                       'esac' % message)
        return assemblypipeline.assemble_batch(
            assemblyconf.load_all([self.conf("s", Reads_quality_filter="no", Denovo_assembly="no")]),
            self.settings(installation_directory=self.inst.dir), log=self.lines.append)[0]

    def test_ragout_placing_no_contig_fails_with_the_known_base_message(self):
        # no contig reaches the largest block size, so ragout's permutations file is empty
        result = self.ragout_fails("Permutations file is empty")
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "3 (scaffolding)")
        self.assertIn("none of the sample's contigs could be placed on the reference", result.reason)

    def test_ragout_finding_no_block_at_all_fails_the_same_way(self):
        # every contig is under 500 bp, so there is no block of any size
        result = self.ragout_fails("No sequences read for genome scaffolds. Check recipe for correctness.")
        self.assertIn("none of the sample's contigs could be placed on the reference", result.reason)

    def test_any_other_ragout_failure_stays_a_plain_tool_error(self):
        # not a thin sample: nothing should claim it was one. The contigs say so (#431) -- without them
        # this sample is thin, and the check below would be reading an empty file, not a healthy one.
        self.contigs(200000)
        result = self.ragout_fails("Some other ragout problem")
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "3 (scaffolding)")
        self.assertNotIn("could be placed", result.reason)
        self.assertIn("exited 1", result.reason)

    def test_a_tool_crash_on_a_thin_sample_fails_with_the_known_base_message(self):
        # S13: SPAdes aborts on the centre read set before ragout runs, so none of ragout's phrases
        # appear and no scaffold is ever written. The sample is thin, and should be told so (#431).
        self.contigs(1861)
        result = self.ragout_fails("spades.py failed (exit 21): Invalid kmer coverage histogram")
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "3 (scaffolding)")
        self.assertIn("the sample's contigs hold only 1,861 known bases", result.reason)
        self.assertNotIn("of the scaffold", result.reason)   # none was built

    def test_a_tool_crash_on_a_sample_with_contigs_keeps_the_tool_s_error(self):
        # the same crash on a healthy sample is a fault to investigate, not a thin sample
        self.contigs(200000)
        result = self.ragout_fails("spades.py failed (exit 21): Invalid kmer coverage histogram")
        self.assertFalse(result.ok)
        self.assertNotIn("the sample's contigs hold only", result.reason)
        self.assertIn("exited 1", result.reason)

    def test_a_short_scaffold_fails_the_sample_in_stage_3(self):
        result = self.scaffolding(known=41697)
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "3 (scaffolding)")
        self.assertIn("only 41,697 bases of the scaffold come from the sample's contigs", result.reason)

    def test_the_guard_runs_before_the_gaps_are_filled_from_published_strains(self):
        # gapPrediction.py would make it 400,000 bases; the sample must still fail on its own 41,697
        result = self.scaffolding(known=41697, filled=400000)
        self.assertFalse(result.ok)
        self.assertFalse(os.path.exists(os.path.join(self.batch_dir, "s", "3_scaffoldsOrientation",
                                                     "filledGenome.fasta")))

    def test_a_scaffold_over_the_floor_goes_on_to_gap_filling(self):
        result = self.scaffolding(known=150000)
        self.assertTrue(os.path.exists(os.path.join(self.batch_dir, "s", "3_scaffoldsOrientation",
                                                    "filledGenome.fasta")))
        self.assertNotIn("come from the sample's contigs", result.reason or "")


class AStageFourScaffold(BatchFolder):
    """Stage 4 with scaffolding switched off, so the scaffold comes from an earlier run (#407).

    Stage 4 cuts the scaffold into three portions by fixed coordinates, so a short one makes a portion
    that runs backwards and comes out empty. The same floor is checked before any portion is cut: the
    sample fails with a message about itself instead of `bowtie2-build` failing on an empty file.
    """

    def scaffold(self, known):
        folder = os.path.join(self.batch_dir, "s", "3_scaffoldsOrientation")
        os.makedirs(folder)
        write_fasta(os.path.join(folder, "finalScaffold.fasta"), "A" * known)
        os.makedirs(os.path.join(self.batch_dir, "s", "2_spadesAssembly"))
        open(os.path.join(self.batch_dir, "s", "2_spadesAssembly", "scaffolds.fasta"), "w").close()
        return assemblypipeline.assemble_batch(
            assemblyconf.load_all([self.conf("s", Reads_quality_filter="no", Denovo_assembly="no",
                                             Scaffolding="no")]),
            self.settings(), log=self.lines.append)[0]

    def test_the_scaffold_that_broke_bowtie2_build_now_fails_with_a_reason(self):
        result = self.scaffold(known=18720)   # the clinical sample's scaffold, to the base
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "4 (first consensus)")
        self.assertIn("only 18,720 bases of the scaffold come from the sample's contigs", result.reason)
        self.assertNotIn("unambiguous", result.reason)


if __name__ == "__main__":
    unittest.main()
