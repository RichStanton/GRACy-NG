"""A sample with no HCMV reads is a result, not a failure (#289), with the real tools.

Reads filtering and genotyping complete it with a warning, and so does reads filtering when its steps
leave no reads at all. A read file with no reads in it is a problem with the user's files: it fails the
input check in all four modules. run_pipeline.py skips the later stages of a sample with nothing to work on.

The reads are made from Merlin, from a random "host" genome (indexed here with bowtie2-build) and from
random sequence that matches neither.
"""

import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_toolrunner import REPO, toolrunner  # noqa: E402

sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
import assemblyconf  # noqa: E402
import assemblypipeline  # noqa: E402
import batch  # noqa: E402
import fullpipeline  # noqa: E402
import genotypingpipeline  # noqa: E402
import readsfilteringpipeline  # noqa: E402
import snpcallingpipeline  # noqa: E402

TOOLS = ("bowtie2", "samtools", "fastuniq", "trim_galore", "jellyfish")
MISSING = [tool for tool in TOOLS
           if not os.path.isfile(os.path.join(REPO, "src", toolrunner.TOOLS[tool][0], "bin", tool))]
COMPLEMENT = str.maketrans("ACGT", "TGCA")
NO_HCMV = "no reads match HCMV (Merlin)"


def sequence(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def merlin():
    with open(os.path.join(REPO, "data", "merlinReference", "hcmv_genome.fasta")) as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">")).upper()


def pairs_from(genome, count, name):
    """`count` pairs of 100-base reads from evenly spaced 300-base fragments: [(name, read 1, read 2)]."""
    step = (len(genome) - 300) // count
    return [("%s%d" % (name, i), genome[i * step:i * step + 100],
             genome[i * step + 200:i * step + 300].translate(COMPLEMENT)[::-1]) for i in range(count)]


@unittest.skipIf(MISSING, "not installed: %s" % ", ".join(MISSING))
class WithTools(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.shared = tempfile.mkdtemp(prefix="no_hcmv_")
        cls.addClassCleanup(shutil.rmtree, cls.shared)
        host = sequence(20000, 1)
        # The "host" also holds a piece of Merlin, so host removal can take a sample's only HCMV reads.
        hcmv = merlin()[100000:110000]
        with open(os.path.join(cls.shared, "host.fasta"), "w") as fh:
            fh.write(">host\n%s\n>shared\n%s\n" % (host, hcmv))
        cls.index = os.path.join(cls.shared, "host")
        build = os.path.join(REPO, "src", toolrunner.TOOLS["bowtie2"][0], "bin", "bowtie2-build")
        subprocess.run([build, "-q", os.path.join(cls.shared, "host.fasta"), cls.index], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        cls.host_pairs = pairs_from(host, 40, "host")
        cls.hcmv_pairs = pairs_from(hcmv, 40, "hcmv")
        cls.other_pairs = pairs_from(sequence(20000, 2), 40, "other")

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="no_hcmv_")
        self.addCleanup(shutil.rmtree, self.dir)
        self.reads, self.out, self.scratch = (os.path.join(self.dir, d) for d in ("reads", "out", "scratch"))
        os.mkdir(self.reads)
        os.mkdir(self.scratch)
        self.addCleanup(os.chdir, os.getcwd())
        self.addCleanup(os.environ.__setitem__, "PATH", os.environ.get("PATH", ""))
        self.lines = []

    def write(self, name, pairs):
        paths = tuple(os.path.join(self.reads, "%s_%d.fastq" % (name, mate)) for mate in (1, 2))
        for mate, path in enumerate(paths, 1):
            with open(path, "w") as fh:
                fh.writelines("@%s/%d\n%s\n+\n%s\n" % (read[0], mate, read[mate], "I" * 100) for read in pairs)
        return paths

    def delivered(self, ending):
        return sorted(name for name in os.listdir(self.out) if name.endswith(ending))

    def text(self, name):
        with open(os.path.join(self.out, name)) as fh:
            return fh.read()

    def log(self, line):
        self.lines.append(str(line))


class ReadsFiltering(WithTools):

    def filter(self, pairs, **overrides):
        """Filter one sample, s; its result, and summaryTable.txt as {row: value}."""
        values = dict(threads=2, batch_dir=self.out, host_removal=False, name_recoding=False, trimming=True,
                      deduplication=True, merlin_alignment=True, installation_directory=REPO + "/",
                      scratch_dir=self.scratch, bowtie_index=self.index + ".rev.1.bt2")
        values.update(overrides)
        settings = readsfilteringpipeline.RunSettings(**values)
        (result,) = readsfilteringpipeline.filter_batch([self.write("s", pairs)], settings, log=self.log)
        self.assertTrue(result.ok, (result.stage, result.reason))
        rows = [line.split("\t") for line in self.text("summaryTable.txt").splitlines()[1:]]
        return result, {row[0]: row[1] for row in rows}

    def assert_zero(self, table, *but):
        """Every row is 0 but these and the original reads' count."""
        for row, value in table.items():
            if row != "Original reads" and row not in but:
                self.assertEqual(float(value), 0, (row, value))

    def test_no_hcmv_reads(self):
        result, table = self.filter(self.other_pairs)
        self.assertEqual(result.warnings, [NO_HCMV])
        self.assertEqual(self.delivered(".fastq"), ["s_tr_1.fastq", "s_tr_2.fastq", "s_tr_dd_1.fastq", "s_tr_dd_2.fastq"])
        self.assertEqual(self.text("s_tr_dd_1.fastq").count("\n"), 160)
        self.assertEqual(self.delivered(".png"), [])
        self.assert_zero(table, *[r for r in table if r.startswith(("Number Reads after", "Percentage Reads after"))])
        self.assertEqual(table["Number Reads after deduplication"], "80.0")
        self.assertIn(NO_HCMV, self.text("s_logFile.txt"))
        self.assertIn("No coverage plot", self.text("s_logFile.txt"))
        self.assertIn(NO_HCMV, "\n".join(self.lines))
        self.assertIn("s: " + NO_HCMV, self.text("batch_summary.txt"))
        self.assertEqual(result.no_reads, NO_HCMV_SHORT)

    def test_filtering_removes_the_only_hcmv_reads(self):
        result, table = self.filter(self.hcmv_pairs + self.other_pairs, host_removal=True, trimming=False)
        self.assertEqual(result.warnings, ["no reads after host reads removal match HCMV (Merlin)"])
        self.assertEqual(self.delivered(".png"), [])   # only the most-filtered reads are plotted (#400)
        self.assertGreater(float(table["Merlin coverage for original reads"]), 0)
        self.assertEqual(float(table["Merlin coverage for reads after host reads removal"]), 0)
        self.assertEqual(float(table["Merlin coverage for deduplicated reads"]), 0)
        self.assertEqual(result.no_reads, NO_HCMV_SHORT)

    def test_every_read_is_the_hosts(self):
        for trimming, names in ((True, "s_nh_tr"), (False, "s_nh")):
            with self.subTest(trimming=trimming):
                shutil.rmtree(self.out, ignore_errors=True)
                result, table = self.filter(self.host_pairs, host_removal=True, trimming=trimming)
                self.assertEqual(result.warnings, [NO_HCMV, "no reads left after host reads removal"])
                for ending in ("_1.fastq", "_2.fastq", "_dd_1.fastq", "_dd_2.fastq"):
                    self.assertEqual(self.text(names + ending), "")
                self.assertEqual(len(self.delivered(".fastq")), 4)
                self.assert_zero(table)
                self.assertEqual(len(table), 20 + 2 * trimming)

    def test_every_read_was_hcmv_and_removed(self):
        result, table = self.filter(self.hcmv_pairs, host_removal=True)
        self.assertEqual(result.warnings, ["no reads left after host reads removal"])
        self.assertGreater(float(table["Merlin coverage for original reads"]), 0)
        self.assertEqual(result.no_reads, "no reads left after filtering")

    def test_without_the_merlin_alignment_only_no_reads_left_is_seen(self):
        result, _ = self.filter(self.other_pairs, merlin_alignment=False)
        self.assertEqual((result.warnings, result.no_reads), ([], None))
        shutil.rmtree(self.out)
        result, _ = self.filter(self.host_pairs, merlin_alignment=False, host_removal=True)
        self.assertEqual(result.warnings, ["no reads left after host reads removal"])

    def test_trimming_leaves_nothing(self):
        adapter = "AGATCGGAAGAGC"   # each read is adapter from its first base
        reads = [("r%d" % i, adapter + sequence(87, i), adapter + sequence(87, 100 + i)) for i in range(20)]
        result, table = self.filter(reads, adapter1=adapter, adapter2=adapter)
        self.assertEqual(result.warnings, [NO_HCMV, "no reads left after adaptor trimming"])
        self.assertEqual(self.text("s_tr_dd_1.fastq"), "")

    def test_a_few_hcmv_reads_are_enough_for_no_warning(self):
        result, table = self.filter(self.hcmv_pairs[:3] + self.other_pairs)
        self.assertEqual((result.warnings, result.no_reads), ([], None))
        self.assertEqual(self.delivered(".png"), ["s_tr_dd_covPlot.png"])   # the most-filtered reads (#400)


NO_HCMV_SHORT = "no reads match HCMV"


class Genotyping(WithTools):

    def genotype(self, pairs):
        settings = genotypingpipeline.RunSettings(
            batch_dir=self.out, min_reads=10, min_share=0.01, threads=2, scratch_dir=self.scratch,
            db_file=os.path.join(REPO, "src/scripts/genotyping/kmerDB/mainDB_seqs_filtered.txt"),
            installation_directory=REPO + "/")
        (result,) = genotypingpipeline.genotype_batch([self.write("s", pairs)], settings, log=self.log)
        self.assertTrue(result.ok, (result.stage, result.reason))
        return result

    def test_no_hcmv_reads(self):
        result = self.genotype(self.other_pairs)
        self.assertEqual(result.warnings, [NO_HCMV])
        self.assertEqual(self.text("s_1_IDCard.txt").splitlines(), genotypingpipeline.orderedHyperLoci)
        self.assertIn(NO_HCMV, self.text("s_1_logFile.txt"))
        self.assertIn("s: " + NO_HCMV, self.text("batch_summary.txt"))
        self.assertEqual(os.listdir(self.scratch), [])

    def test_a_few_hcmv_reads(self):
        low, breadth, no_call = self.genotype(self.hcmv_pairs[:3] + self.other_pairs).warnings   # #293, #409
        self.assertRegex(low, r"^low coverage \(\d\.\d-fold, below 40\)")
        self.assertTrue(breadth.startswith("low breadth: reads cover 0% of Merlin"), breadth)
        self.assertTrue(no_call.startswith("no call in 13 of 13 genes (rl5a, "))
        self.assertEqual(self.text("s_1_IDCard.txt").splitlines(), genotypingpipeline.orderedHyperLoci)


class AFileWithNoReads(WithTools):
    """Each module's input check fails the sample, naming the file."""

    def setUp(self):
        super().setUp()
        self.pair = self.write("neg", self.other_pairs)
        open(self.pair[0], "w").close()
        os.mkdir(self.out)

    def assert_refused(self, result):
        self.assertFalse(result.ok)
        self.assertEqual((result.stage, result.reason), ("input check", "FastqError: neg_1.fastq: holds no reads"))

    def test_reads_filtering(self):
        settings = readsfilteringpipeline.RunSettings(
            threads=2, batch_dir=self.out, host_removal=False, name_recoding=False, trimming=False,
            deduplication=False, merlin_alignment=False, installation_directory=REPO + "/", scratch_dir=self.scratch)
        self.assert_refused(readsfilteringpipeline.filter_batch([self.pair], settings, log=self.log)[0])

    def test_genotyping(self):
        settings = genotypingpipeline.RunSettings(
            batch_dir=self.out, db_file="unused", min_reads=10, min_share=0.01, threads=2,
            installation_directory=REPO + "/", scratch_dir=self.scratch)
        self.assert_refused(genotypingpipeline.genotype_one(self.pair, settings, log=self.log))

    def test_snp_calling(self):
        settings = snpcallingpipeline.RunSettings(
            threads=2, base_quality=30, deduplication=True, batch_dir=self.out, installation_directory=REPO + "/",
            reference_fasta=os.path.join(REPO, "data/merlinReference/hcmv_genome.fasta"), annotation_gff="",
            cds_fasta="", scratch_dir=self.scratch)
        self.assert_refused(snpcallingpipeline.call_snps_one(self.pair, settings, log=self.log))

    def test_assembly(self):
        plan, written = assemblyconf.confs_from_reads(list(self.pair), out=self.out)
        self.assertEqual(plan.problems, [])
        settings = assemblypipeline.RunSettings(threads=2, memory_gb=4, keep_intermediate=False,
                                                installation_directory=REPO + "/", batch_dir=self.out)
        self.assert_refused(assemblypipeline.assemble_one(assemblyconf.load(written[0]), settings, self.log))


class AFullRun(WithTools):
    """Real reads filtering; stand-ins for the other stages, which the pipeline smoke run covers."""

    def test_a_negative_an_all_host_and_a_normal_sample(self):
        self.write("a_negative", self.other_pairs)
        self.write("b_host", self.hcmv_pairs)   # HCMV reads, all of them removed as host
        self.write("c_normal", pairs_from(merlin()[:90000], 40, "n"))
        ran = []

        def stand_in(stage):
            def run(sample, settings, folder, scratch, log):
                ran.append((sample.name, stage))
                return batch.SampleResult(sample.name, ok=True)
            return run
        stages = {stage: stand_in(stage) for stage in fullpipeline.STAGES}
        stages[fullpipeline.FILTERING] = fullpipeline.STAGE_FUNCTIONS[fullpipeline.FILTERING]
        result = fullpipeline.run_all(
            fullpipeline.RunSettings(reads_dir=self.reads, out_dir=self.out, host_index=self.index,
                                     installation_directory=REPO + "/", threads=2),
            log=self.log, stages=stages, command_line="x")
        self.assertEqual(result.problems, [])
        later = fullpipeline.STAGES[1:]
        self.assertEqual(ran, [("c_normal", stage) for stage in later])
        self.assertEqual(result.rows, [
            ("a_negative", fullpipeline.FILTERING, "warnings (%s)" % NO_HCMV)]
            + [("a_negative", stage, "skipped (no reads match HCMV)") for stage in later]
            + [("b_host", fullpipeline.FILTERING, "warnings (no reads left after host reads removal)")]
            + [("b_host", stage, "skipped (no reads left after filtering)") for stage in later]
            + [("c_normal", stage, "ok") for stage in fullpipeline.STAGES])
        self.assertEqual(result.exit_code, 0)
        header = self.text("1_readsFiltering/summaryTable.txt").splitlines()[0]
        self.assertEqual(header.split(), ["Statistics", "a_negative", "b_host", "c_normal"])


if __name__ == "__main__":
    unittest.main()
