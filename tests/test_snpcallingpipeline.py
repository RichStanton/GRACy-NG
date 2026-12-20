"""The headless SNP calling pipeline (src/scripts/utils/snpcallingpipeline.py), #135 / ADR-0007.

These run without Qt or the toolchain, so they run in CI. A sample whose reads fail the input check
(#86) fails before any tool runs; one whose reads pass fails at its first tool (the reference index,
on a reference with nothing in it): enough to drive the batch end to end.
"""

import contextlib
import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UTILS = os.path.join(REPO, "src", "scripts", "utils")
sys.path.insert(0, UTILS)

import batch  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_toolrunner import FakeInstall, toolrunner  # noqa: E402
import snpcallingpipeline as scp  # noqa: E402

GOOD_1 = "@r1/1\nACGT\n+\nIIII\n"
GOOD_2 = "@r1/2\nACGT\n+\nIIII\n"
CUT_1 = "@r1/1\nACGT\n"   # cut off after the sequence line: fails the input check


class Batch(unittest.TestCase):
    """A batch folder, a scratch folder and a caller's folder, each empty to start with."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.reads = os.path.join(self.dir, "reads")
        self.batch_dir = os.path.join(self.dir, "out")
        self.scratch = os.path.join(self.dir, "scratch")
        self.caller = os.path.join(self.dir, "caller")
        for d in (self.reads, self.scratch, self.caller):
            os.mkdir(d)
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        os.chdir(self.caller)
        self.addCleanup(os.environ.__setitem__, "PATH", os.environ.get("PATH", ""))
        self.lines = []
        for name in ("empty_reference.fasta", "ann.gff", "cds.fasta"):   # no genes, so they agree (#330)
            open(os.path.join(self.dir, name), "w").close()

    def pair(self, name, read1=CUT_1, read2=GOOD_2):
        paths = []
        for n, text in ((1, read1), (2, read2)):
            paths.append(os.path.join(self.reads, "%s_%d.fastq" % (name, n)))
            with open(paths[-1], "w") as fh:
                fh.write(text)
        return tuple(paths)

    def settings(self, **overrides):
        values = dict(threads=4, base_quality=30, deduplication=True,
                      reference_fasta=os.path.join(self.dir, "empty_reference.fasta"),
                      annotation_gff=os.path.join(self.dir, "ann.gff"), cds_fasta=os.path.join(self.dir, "cds.fasta"),
                      batch_dir=self.batch_dir, installation_directory=REPO + "/", scratch_dir=self.scratch)
        values.update(overrides)
        return scp.RunSettings(**values)

    def run_batch(self, pairs, on_sample=None, **overrides):
        return scp.call_snps_batch(list(pairs), self.settings(**overrides), log=self.lines.append,
                                   on_sample=on_sample)

    def out(self, name):
        return os.path.join(self.batch_dir, name)


class NoWindowNeeded(unittest.TestCase):

    def test_importing_the_pipeline_loads_no_qt(self):
        # A fresh interpreter: this test process may have loaded Qt for other tests.
        code = ("import sys; sys.path.insert(0, %r); import snpcallingpipeline; "
                "print(sorted(m for m in sys.modules if m.split('.')[0] in ('PyQt5', 'numpy', 'matplotlib')))"
                % UTILS)
        out = subprocess.run([sys.executable, "-c", code], stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertEqual(out.stdout.strip(), "[]")



class OneSample(Batch):
    """#234: call_snps_one runs one sample as the batch does, returning its SampleResult, so the
    one-command runner records each sample as the window does (marker, stage, warnings)."""

    def test_a_failed_sample_gets_its_marker_and_stage(self):
        result = scp.call_snps_one(self.pair("broken"), self.settings(), log=self.lines.append)
        self.assertEqual((result.name, result.ok, result.stage), ("broken", False, "input check"))
        self.assertEqual(result.marker, self.out("broken_FAILED"))
        self.assertTrue(os.path.isfile(result.marker))
        self.assertTrue(any("Sample broken FAILED in stage input check" in l for l in self.lines))
        self.assertEqual(os.getcwd(), self.caller)

    def test_a_completed_sample_keeps_its_warnings(self):
        def completed(dataset, ctx, settings, log, outputFolder, on_sample=None):
            ctx.name = "a"
            ctx.sample_dir = outputFolder
            ctx.logFile = open(os.path.join(outputFolder, "a_logFile.txt"), "w")
            ctx.files.append(ctx.logFile)
            ctx.warnings.append("a warning")
        real = scp._call_snps_sample
        scp._call_snps_sample = completed
        self.addCleanup(setattr, scp, "_call_snps_sample", real)
        result = scp.call_snps_one(self.pair("a"), self.settings())
        self.assertEqual((result.name, result.ok, result.warnings), ("a", True, ["a warning"]))
        self.assertEqual(os.getcwd(), self.caller)

    def test_the_batch_runs_each_sample_through_it(self):
        seen = []
        real = scp.call_snps_one

        def spy(pair, settings, log=print, on_sample=None):
            seen.append(pair)
            return real(pair, settings, log, on_sample)
        scp.call_snps_one = spy
        self.addCleanup(setattr, scp, "call_snps_one", real)
        a, b = self.pair("a"), self.pair("b")
        self.run_batch([a, b])
        self.assertEqual(seen, [a, b])

class ABatch(Batch):

    def test_a_failed_sample_and_the_batch_carries_on(self):
        results = self.run_batch([self.pair("broken"), self.pair("other")])
        self.assertEqual([(r.name, r.ok, r.stage) for r in results],
                         [("broken", False, "input check"), ("other", False, "input check")])
        self.assertTrue(os.path.isfile(self.out("broken_FAILED")))
        self.assertTrue(os.path.isfile(self.out("other_FAILED")))
        with open(self.out(batch.SUMMARY_NAME)) as fh:
            self.assertIn("0 of 2 samples completed", fh.read())
        self.assertTrue(any("Sample broken FAILED in stage input check" in l for l in self.lines))

    def test_a_completed_samples_result_has_its_log(self):
        # #156: recorded with batch.record_success, as every other module's completed samples are.
        # A completed sample needs the toolchain, so the sample is a stand-in that sets up its
        # context as the real one does; the batch's recording is what's tested.
        def completed(dataset, ctx, settings, log, outputFolder, on_sample=None):
            ctx.name = "a"
            ctx.sample_dir = outputFolder
            ctx.logFile = open(os.path.join(outputFolder, "a_logFile.txt"), "w")
            ctx.files.append(ctx.logFile)
        real = scp._call_snps_sample
        scp._call_snps_sample = completed
        self.addCleanup(setattr, scp, "_call_snps_sample", real)
        results = self.run_batch([self.pair("a")])
        self.assertEqual([(r.name, r.ok, r.log) for r in results], [("a", True, self.out("a_logFile.txt"))])

    def test_the_pairs_run_in_selection_order(self):
        results = self.run_batch([self.pair("zeta"), self.pair("alpha"), self.pair("mid")])
        self.assertEqual([r.name for r in results], ["zeta", "alpha", "mid"])

    def test_each_sample_is_announced_first(self):
        seen = []

        def on_sample(pair):   # before anything else in the sample: no log file yet
            name = os.path.basename(pair[0])[:-len("_1.fastq")]
            seen.append((pair, os.path.exists(self.out(name + "_logFile.txt"))))
        b, a = self.pair("b"), self.pair("a")
        self.run_batch([b, a], on_sample=on_sample)
        self.assertEqual(seen, [(b, False), (a, False)])

    def test_it_works_in_the_scratch_folder_and_gives_the_callers_folder_back(self):
        # Reads that pass the check: the sample makes its temp folder, then fails at the reference index.
        results = self.run_batch([self.pair("a", read1=GOOD_1)])
        self.assertEqual((results[0].ok, results[0].stage), (False, "reference index"))
        self.assertEqual(os.getcwd(), self.caller)
        self.assertEqual(os.listdir(self.caller), [])
        self.assertEqual(os.listdir(self.scratch), ["sample_tempFolder"])   # plain names inside (#341)

    def test_the_callers_folder_is_given_back_when_the_batch_raises(self):
        def boom(pair):   # Ctrl-C still stops the run: the batch catches only Exception
            raise KeyboardInterrupt
        with self.assertRaises(KeyboardInterrupt):
            self.run_batch([self.pair("a")], on_sample=boom)
        self.assertEqual(os.getcwd(), self.caller)

    def test_call_snps_sample_raises_what_failed_it(self):
        from fastqcheck import FastqError
        with self.assertRaises(FastqError):
            scp.call_snps_sample(self.pair("a"), self.settings(), log=self.lines.append)
        self.assertEqual(os.getcwd(), self.caller)
        self.assertTrue(os.path.isfile(self.out("a_logFile.txt")))


class TheInputsAreCheckedFirst(Batch):
    """Today's five checks before a run (#135 decision 3), in today's order, with today's texts."""

    OUTPUT = ("An output folder should be selected.",
              "You should open the folder where all the produced output files will be saved")
    FILES = ("No fastq files has been selected.", "You should select at least one paired end reads dataset.\n ")
    REFERENCE = ("A reference genome should be provided",
                 "You should open the fasta formatted sequence file of the genome you are working on")
    ANNOTATION = ("An annotation file should be provided",
                  "You should open the gff formatted annotation file of the genome you are working on")
    CDS = ("A CDS file should be provided",
           "You should open the fasta formatted coding sequence file of the genome you are working on")

    def problems(self, pairs=None, **overrides):
        pairs = [self.pair("a")] if pairs is None else pairs
        return [(p.text, p.detail) for p in scp.check_inputs(pairs, self.settings(**overrides))]

    def test_good_inputs(self):
        self.assertEqual(self.problems(), [])

    def test_a_blank_output_folder_is_no_folder(self):
        # #150: the entry's placeholder isn't text, so "" (or spaces) is the only "no folder".
        for blank in ("", "   "):
            with self.subTest(batch_dir=blank):
                self.assertEqual([t for t, _ in self.problems(batch_dir=blank)], ["An output folder should be selected."])
        self.assertEqual(self.problems(batch_dir="results"), [])

    def test_each_check(self):
        for overrides, expected in ((dict(batch_dir=""), self.OUTPUT),
                                    (dict(pairs=[]), self.FILES),
                                    (dict(reference_fasta=""), self.REFERENCE),
                                    (dict(annotation_gff=""), self.ANNOTATION),
                                    (dict(cds_fasta=""), self.CDS)):
            with self.subTest(overrides=overrides):
                self.assertEqual(self.problems(**overrides), [expected])

    def test_all_problems_in_todays_order(self):
        self.assertEqual(self.problems(pairs=[], batch_dir="", reference_fasta="",
                                       annotation_gff="", cds_fasta=""),
                         [self.OUTPUT, self.FILES, self.REFERENCE, self.ANNOTATION, self.CDS])

    def test_call_snps_batch_raises_before_anything_runs_or_is_written(self):
        with self.assertRaises(ValueError) as caught:
            self.run_batch([], cds_fasta="")
        self.assertIn("No fastq files", str(caught.exception))
        self.assertIn("CDS file", str(caught.exception))
        self.assertFalse(os.path.exists(self.batch_dir))
        self.assertEqual(os.listdir(self.scratch), [])
        self.assertEqual(self.lines, [])


class FakeTools(Batch):
    """A fake installation whose tools record their arguments (#155): a sample whose reads pass the
    input check runs every step up to lofreq, which writes no VCF, so it fails there."""

    TOOLS = ("python", "trim_galore", "fastuniq", "prinseq-lite.pl", "bowtie2", "samtools", "java", "lofreq")

    def setUp(self):
        super().setUp()
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        self.calls = os.path.join(self.dir, "calls.txt")
        for env in ("condaApp", "condaCurrent", "condaTools", "condaLegacy", "condaSpades", "condaLofreq"):
            for tool in self.TOOLS:
                self.inst.tool(env, tool, 'echo "$(basename "$0") $*" >> %s' % self.calls)
        self.inst.tool("condaTools", "bowtie2-build", "")   # a script run by the env's python
        # picard's MarkDuplicates writes its metrics (M=...), which the log's duplicates line is read from (#340)
        metrics = os.path.join(self.dir, "fake.metrics")
        with open(metrics, "w") as fh:
            fh.write(METRICS % "library\t0\t2\t0\t0\t0\t1\t0\t0.5\t3\n")
        for env in ("condaApp", "condaCurrent", "condaTools", "condaLegacy", "condaSpades", "condaLofreq"):
            self.inst.tool(env, "java", 'echo "$(basename "$0") $*" >> %s\n'
                           'for a in "$@"; do case "$a" in M=*) cp %s "${a#M=}";; esac; done' % (self.calls, metrics))
        jar = os.path.join(self.inst.root, "src", "condaCurrent", "share", "picard-3.5.0-1", "picard.jar")
        os.makedirs(os.path.dirname(jar))   # picard is its jar, run by the env's java (#356)
        open(jar, "w").close()
        # prinseq writes its -out_good pair, as the real one does: the poly-G/C step reads it in-process (#337).
        for env in ("condaApp", "condaCurrent", "condaTools", "condaLegacy", "condaSpades", "condaLofreq"):
            self.inst.tool(env, "prinseq-lite.pl", 'echo "$(basename "$0") $*" >> %s\n'
                           'while [ $# -gt 0 ]; do [ "$1" = -out_good ] && out=$2; shift; done\n'
                           'printf "%%s" "$PRINSEQ_1" > "${out}_1.fastq"; printf "%%s" "$PRINSEQ_2" > "${out}_2.fastq"'
                           % self.calls)
        os.environ["PRINSEQ_1"], os.environ["PRINSEQ_2"] = GOOD_1, GOOD_2
        self.addCleanup(os.environ.pop, "PRINSEQ_1", None)
        self.addCleanup(os.environ.pop, "PRINSEQ_2", None)
        for script in ("polyAn.py", "buildTable.py"):
            path = os.path.join(self.inst.root, "src", "scripts", "snpCalling", "utils", script)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            open(path, "w").close()
        self.reference = os.path.join(self.dir, "refs", "merlin.fasta")
        os.mkdir(os.path.dirname(self.reference))
        with open(self.reference, "w") as fh:
            fh.write(">merlin\nACGT\n")


class TheReferenceIsIndexedAsACopy(FakeTools):
    """#155: samtools faidx writes <reference>.fai beside the FASTA it's given, and lofreq reads it
    from there; so both get a copy in the sample's temp folder, never the user's reference (whose
    folder may be read-only)."""

    def test_faidx_and_lofreq_get_the_copy(self):
        self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                       reference_fasta=self.reference)
        with open(self.calls) as fh:
            calls = [line.split() for line in fh]
        faidx = [c for c in calls if c[:2] == ["samtools", "faidx"]]
        lofreq = [c for c in calls if c[0] == "lofreq"]
        self.assertEqual(len(faidx), 1)   # the second, after lofreq, is gone
        self.assertEqual(len(lofreq), 1)
        copy = faidx[0][2]
        self.assertEqual(copy, "sample_tempFolder/reference.fasta")   # any genome name works (#341)
        self.assertEqual(lofreq[0][lofreq[0].index("-f") + 1], copy)
        for c in faidx + lofreq:
            self.assertNotIn(self.reference, c)


class TheStepsGoToTheLogOnly(FakeTools):
    """#156: each step was printed beside its log line, and the window's log prints too, so the
    terminal showed every step twice. Only the batch summary is printed."""

    def test_only_the_summary_is_printed(self):
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                           reference_fasta=self.reference)
        self.assertTrue(any("Calling SNPs with lofreq" in l for l in self.lines))   # it got that far
        with open(self.out(batch.SUMMARY_NAME)) as fh:
            summary = fh.read()
        self.assertEqual(printed.getvalue().strip(), summary.strip())


class RestoreReference(unittest.TestCase):
    """#155: lofreq's VCF header names the reference it was given (the copy, deleted with the temp
    folder); the user's path is put back, so the VCF is as it was before."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.vcf = os.path.join(self.dir, "a_SNPs.vcf")

    def restored(self, text):
        with open(self.vcf, "w") as fh:
            fh.write(text)
        scp.restore_reference(self.vcf, "a_tmp/merlin.fasta", "/refs/merlin.fasta")
        with open(self.vcf) as fh:
            return fh.read()

    def test_the_two_header_lines_get_the_users_path(self):
        text = ("##fileformat=VCFv4.0\n"
                "##source=lofreq call -q 30 -Q 30 -f a_tmp/merlin.fasta --no-default-filter -r m:1-9 -o x.vcf.gz a.bam \n"
                "##reference=a_tmp/merlin.fasta\n"
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Raw Depth\">\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "merlin\t5\t.\tA\tG\t60\tPASS\tDP=10;note=a_tmp/merlin.fasta\n")
        self.assertEqual(self.restored(text), text
                         .replace("-f a_tmp/merlin.fasta", "-f /refs/merlin.fasta")
                         .replace("##reference=a_tmp/merlin.fasta", "##reference=/refs/merlin.fasta"))

    def test_only_those_lines_change(self):
        text = "##fileformat=VCFv4.0\n##contig=a_tmp/merlin.fasta\n#CHROM\tPOS\n"
        self.assertEqual(self.restored(text), text)


class ListFiles(Batch):

    def test_the_matching_paths_sorted_one_per_line(self):
        for name in ("b_SNPs.vcf", "a_SNPs.vcf", "c.txt"):
            open(os.path.join(self.dir, name), "w").close()
        dest = os.path.join(self.dir, "list")
        scp.listFiles(os.path.join(self.dir, "*SNPs.vcf"), dest)
        with open(dest) as fh:
            self.assertEqual(fh.read(), "".join(os.path.join(self.dir, n) + "\n" for n in ("a_SNPs.vcf", "b_SNPs.vcf")))


if __name__ == "__main__":
    unittest.main()


class PolyTailsAreCutInProcess(FakeTools):
    """#337: prinseq's reads go through polytails.trim_poly_tails, in the sample's temp folder, and bowtie2
    aligns what it wrote; the step's line goes to the sample's log. trimPolyN.py, run as a script, cut 40
    bases off every read."""

    def test_the_tails_are_cut_and_the_reads_aligned(self):
        kept = "ACGTTGCA" * 11 + "TATATATA"         # 96 bases, ending in no G or C, then a poly-G tail
        tail_1 = "@r1/1\n%s\n+\n%s\n" % (kept + "G" * 30, "I" * 126)
        whole_2 = "@r1/2\n%s\n+\n%s\n" % ("TTGCAACG" * 12, "I" * 96)
        short = "@r2/1\n%s\n+\n%s\n" % ("ACGT" * 25, "I" * 100)   # 100 bases: kept whole now
        os.environ["PRINSEQ_1"] = tail_1 + short
        os.environ["PRINSEQ_2"] = whole_2 + short.replace("/1", "/2")
        self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                       reference_fasta=self.reference)
        with open(self.calls) as fh:
            (bowtie2,) = [line.split()[1:] for line in fh if line.startswith("bowtie2 ")]
        reads = [bowtie2[bowtie2.index(flag) + 1] for flag in ("-1", "-2")]
        self.assertEqual(reads, ["sample_tempFolder/sample_polytails_1.fastq",
                                 "sample_tempFolder/sample_polytails_2.fastq"])
        with open(os.path.join(self.scratch, reads[0])) as fh:
            self.assertEqual(fh.read(), "@r1/1\n%s\n+\n%s\n" % (kept, "I" * 96) + short)
        with open(self.out("a_logFile.txt")) as fh:
            self.assertIn("poly-G/C tails: 1 reads trimmed (1 G, 0 C), 0 pairs left under 80 bases and removed\n",
                          fh.read())


class TrimGaloreCalls(FakeTools):
    """#215: Trim Galore 2.x needs no cutadapt, so no `--path_to_cutadapt` (#200 passed the runner's), and its
    poly-G auto-detection is off (`--no_poly_g`), as in reads filtering: GRACy cuts the tails itself (#337)."""

    def trim_galore_args(self):
        self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                       reference_fasta=self.reference)
        with open(self.calls) as fh:
            (args,) = [line.split()[1:] for line in fh if line.startswith("trim_galore ")]
        return args

    def test_paired_no_poly_g_and_no_cutadapt(self):
        args = self.trim_galore_args()
        self.assertEqual(args[:4], ["--paired", "--no_poly_g", "-q", "0"])
        self.assertNotIn("--path_to_cutadapt", args)


class PairsUpTo1000BasesApartCount(FakeTools):
    """#344: lofreq leaves out pairs bowtie2 calls improper, and bowtie2's defaults call pairs over 500
    bases apart improper, and pairs whose reads run past each other. At 13-fold `merlinVar` that left 74
    of 3,893 known SNPs found. SNP calling aligns with the options assembly's consensus uses (#321),
    from the one place they live."""

    def bowtie2_args(self):
        self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                       reference_fasta=self.reference)
        with open(self.calls) as fh:
            (args,) = [line.split()[1:] for line in fh if line.startswith("bowtie2 ")]
        return args[:args.index("-1")]

    def test_the_options_live_in_alignment(self):
        import alignment
        self.assertEqual(alignment.PILEUP_PAIRS, ("-X", "1000", "--dovetail"))

    def test_snp_calling_aligns_end_to_end_with_them(self):
        self.assertEqual(self.bowtie2_args(), ["--end-to-end", "-X", "1000", "--dovetail"])


class DeduplicationIsPicardsAlone(FakeTools):
    """#340: fastuniq removed every pair with identical sequences, whatever "Perform deduplication" said,
    so "No" still collapsed them. Now the setting controls picard alone: with No every pair is kept."""

    def tools_run(self, deduplication):
        self.run_batch([self.pair("a", read1=GOOD_1)], installation_directory=self.inst.dir,
                       reference_fasta=self.reference, deduplication=deduplication)
        with open(self.calls) as fh:
            return [line.split()[0] for line in fh]

    def test_no_fastuniq_either_way(self):
        for deduplication in (True, False):
            with self.subTest(deduplication=deduplication):
                open(self.calls, "w").close()
                self.assertNotIn("fastuniq", self.tools_run(deduplication))

    def test_prinseq_cleans_trim_galores_reads(self):
        self.tools_run(True)
        with open(self.calls) as fh:
            (args,) = [line.split()[1:] for line in fh if line.startswith("prinseq-lite.pl ")]
        self.assertEqual([args[args.index("-fastq") + 1], args[args.index("-fastq2") + 1]],
                         ["sample_tempFolder/reads_1_val_1.fq", "sample_tempFolder/reads_2_val_2.fq"])

    def test_picard_marks_duplicates_only_with_yes(self):
        self.assertIn("java", self.tools_run(True))
        open(self.calls, "w").close()
        self.assertNotIn("java", self.tools_run(False))


# picard 3.5.0's MarkDuplicates metrics, as written for merlinVar (numbers from the smoke sample).
METRICS = """## htsjdk.samtools.metrics.StringHeader
# MarkDuplicates INPUT=[in.bam] OUTPUT=out.bam METRICS_FILE=m.txt
## htsjdk.samtools.metrics.StringHeader
# Started on: Wed Dec 16 08:29:29 GMT 2026

## METRICS CLASS\tpicard.sam.DuplicationMetrics
LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\tUNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE
%s
## HISTOGRAM\tjava.lang.Double
BIN\tCoverageMult\tall_sets\tnon_optical_sets
1.0\t1\t99685\t99685
"""


class TheDuplicatesLine(Batch):
    """#340: the sample's log says how many pairs picard marked, from its metrics, or that duplicates were
    kept. No warning either way."""

    def metrics(self, *rows):
        path = os.path.join(self.dir, "output.metrics")
        with open(path, "w") as fh:
            fh.write(METRICS % "".join(row + "\n" for row in rows))
        return path

    def test_marked_pairs_of_all_pairs(self):
        path = self.metrics("library\t0\t99907\t0\t148\t0\t111\t0\t0.001111\t44927991")
        self.assertEqual(scp.duplicates_line(path), "duplicates: 111 of 99,907 pairs (0.1%) marked and ignored")

    def test_thousands_and_one_decimal(self):
        path = self.metrics("library\t0\t25000\t0\t0\t0\t1204\t3\t0.04816\t300000")
        self.assertEqual(scp.duplicates_line(path), "duplicates: 1,204 of 25,000 pairs (4.8%) marked and ignored")

    def test_every_library_counts(self):
        path = self.metrics("a\t0\t1000\t0\t0\t0\t100\t0\t0.1\t9000", "b\t0\t3000\t0\t0\t0\t900\t0\t0.3\t5000")
        self.assertEqual(scp.duplicates_line(path), "duplicates: 1,000 of 4,000 pairs (25.0%) marked and ignored")

    def test_no_pairs(self):
        path = self.metrics("library\t0\t0\t0\t20\t0\t0\t0\t?\t0")
        self.assertEqual(scp.duplicates_line(path), "duplicates: 0 of 0 pairs marked and ignored")

    def test_with_no_nothing_is_marked(self):
        self.assertEqual(scp.DUPLICATES_KEPT, "duplicates: kept, none marked (Perform deduplication: No)")

