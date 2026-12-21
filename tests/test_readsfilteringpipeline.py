"""The headless reads filtering pipeline (src/scripts/utils/readsfilteringpipeline.py), #133 / ADR-0007.

These run without Qt, numpy, matplotlib or the toolchain, so they run in CI. With every step switched
off a sample runs no tool (its reads are copied, counted and moved to the batch folder), and a sample
whose reads fail the input check (#86) fails before any tool runs: enough to drive the batch end to end.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UTILS = os.path.join(REPO, "src", "scripts", "utils")
sys.path.insert(0, UTILS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # test_toolrunner's FakeInstall

import batch  # noqa: E402
import readsfilteringpipeline as rfp  # noqa: E402

GOOD_1 = "@r1/1\nACGT\n+\nIIII\n@r2/1\nACGT\n+\nIIII\n"
GOOD_2 = "@r1/2\nACGT\n+\nIIII\n@r2/2\nACGT\n+\nIIII\n"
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

    def pair(self, name, read1=GOOD_1, read2=GOOD_2):
        paths = []
        for n, text in ((1, read1), (2, read2)):
            paths.append(os.path.join(self.reads, "%s_%d.fastq" % (name, n)))
            with open(paths[-1], "w") as fh:
                fh.write(text)
        return tuple(paths)

    def settings(self, **overrides):
        values = dict(threads=4, batch_dir=self.batch_dir, host_removal=False, name_recoding=False,
                      trimming=False, deduplication=False, merlin_alignment=False,
                      installation_directory=REPO + "/", scratch_dir=self.scratch)
        values.update(overrides)
        return rfp.RunSettings(**values)

    def run_batch(self, pairs, **overrides):
        return rfp.filter_batch(list(pairs), self.settings(**overrides), log=self.lines.append)

    def out(self, name):
        return os.path.join(self.batch_dir, name)

    def read(self, path):
        with open(path) as fh:
            return fh.read()


class NoWindowNeeded(unittest.TestCase):

    def test_importing_the_pipeline_loads_no_qt_numpy_or_matplotlib(self):
        # A fresh interpreter: this test process may have loaded them for other tests.
        code = ("import sys; sys.path.insert(0, %r); import readsfilteringpipeline; "
                "print(sorted(m for m in sys.modules if m.split('.')[0] in ('PyQt5', 'numpy', 'matplotlib')))"
                % UTILS)
        out = subprocess.run([sys.executable, "-c", code], stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertEqual(out.stdout.strip(), "[]")


class ABatch(Batch):

    def test_a_sample_that_fails_the_input_check_and_one_that_completes(self):
        results = self.run_batch([self.pair("bad", read1=CUT_1), self.pair("good")])

        self.assertEqual([(r.name, r.ok) for r in results], [("bad", False), ("good", True)])
        self.assertEqual(results[0].stage, "input check")
        self.assertTrue(os.path.isfile(self.out("bad_FAILED")))
        self.assertIn("1 of 2 samples completed", self.read(self.out(batch.SUMMARY_NAME)))
        self.assertEqual(self.read(self.out("good_1.fastq")), GOOD_1)
        # The failed sample has no column in the summary table.
        self.assertEqual(self.read(self.out("summaryTable.txt")).splitlines()[:2],
                         ["Statistics\tgood\t", "Original reads\t4.0\t"])
        self.assertTrue(any("Sample bad FAILED in stage input check" in l for l in self.lines))
        self.assertIn("\n\nFiltering complete on all datasets!\n", self.lines)

    def test_recoding_renames_the_outputs_and_the_marker(self):
        table = os.path.join(self.dir, "codes.txt")
        with open(table, "w") as fh:
            fh.write("bad_1.fastq\tpatient7_1.fastq\nbad_2.fastq\tpatient7_2.fastq\n"
                     "good_1.fastq\tpatient8_1.fastq\ngood_2.fastq\tpatient8_2.fastq\n")
        results = self.run_batch([self.pair("bad", read1=CUT_1), self.pair("good")],
                                 name_recoding=True, recoding_file=table)
        self.assertEqual([r.name for r in results], ["patient7", "patient8"])
        self.assertTrue(os.path.isfile(self.out("patient7_FAILED")))
        self.assertTrue(os.path.isfile(self.out("patient8_1.fastq")))

    def test_a_completed_samples_result_has_its_log(self):
        # #147: recorded with batch.record_success, as every other module's completed samples are.
        results = self.run_batch([self.pair("bad", read1=CUT_1), self.pair("good")])
        self.assertEqual(results[1].log, self.out("good_logFile.txt"))

    def test_no_debug_prints_reach_the_terminal(self):
        # #147: the pair, every statistic, the whole statistics table and "finished" were printed.
        import contextlib, io
        shown = io.StringIO()
        with contextlib.redirect_stdout(shown):
            pairs = [self.pair("a"), self.pair("b")]
            self.run_batch(pairs)
        out = shown.getvalue()
        self.assertNotIn(repr(pairs[0]), out)
        self.assertNotIn("Original reads 4.0", out)
        self.assertNotIn("finished", out)
        self.assertIn("2 of 2 samples completed", out)   # the summary stays

    def test_each_sample_is_announced_as_it_starts(self):
        pairs = [self.pair("a"), self.pair("b", read1=CUT_1), self.pair("c")]
        seen = []
        rfp.filter_batch(pairs, self.settings(), log=self.lines.append, on_sample=seen.append)
        self.assertEqual(seen, pairs)

    def test_it_works_in_the_scratch_folder_and_gives_the_callers_folder_back(self):
        where = []
        rfp.filter_batch([self.pair("a"), self.pair("b")], self.settings(), log=self.lines.append,
                         on_sample=lambda pair: where.append(os.getcwd()))
        self.assertEqual(where, [self.scratch, self.scratch])
        self.assertEqual(os.getcwd(), self.caller)
        self.assertEqual(os.listdir(self.caller), [])

    def test_the_callers_folder_is_given_back_when_the_batch_raises(self):
        def boom(pair):
            raise RuntimeError("boom")
        with self.assertRaises(RuntimeError):
            rfp.filter_batch([self.pair("a")], self.settings(), log=self.lines.append, on_sample=boom)
        self.assertEqual(os.getcwd(), self.caller)



class OneSample(Batch):
    """#234: filter_one runs one sample as the batch does, returning its SampleResult, so the
    one-command runner records each sample as the window does; with read_codes and
    write_summary_table it can write summaryTable.txt as filter_batch does."""

    def test_a_failed_sample_gets_its_marker_and_no_statistics(self):
        pair = self.pair("bad", read1=CUT_1)
        statistics = {}
        result = rfp.filter_one(pair, rfp.read_codes([pair], self.settings()), self.settings(),
                                log=self.lines.append, statistics=statistics)
        self.assertEqual((result.name, result.ok, result.stage), ("bad", False, "input check"))
        self.assertEqual(result.marker, self.out("bad_FAILED"))
        self.assertTrue(os.path.isfile(result.marker))
        self.assertEqual(statistics, {})
        self.assertTrue(any("Sample bad FAILED in stage input check" in l for l in self.lines))
        self.assertEqual(os.getcwd(), self.caller)

    def test_a_completed_sample_gives_its_column(self):
        pair = self.pair("good")
        statistics = {}
        result = rfp.filter_one(pair, rfp.read_codes([pair], self.settings()), self.settings(),
                                statistics=statistics)
        self.assertEqual((result.name, result.ok, result.log), ("good", True, self.out("good_logFile.txt")))
        self.assertEqual(statistics, {pair: [4.0]})
        self.assertEqual(self.read(self.out("good_1.fastq")), GOOD_1)
        self.assertEqual(os.getcwd(), self.caller)

    def test_the_summary_table_from_the_columns(self):
        a, b = self.pair("a"), self.pair("b")
        settings = self.settings()
        os.makedirs(self.batch_dir)
        rfp.write_summary_table(self.batch_dir, {a: [4.0], b: [6.0]}, rfp.read_codes([a, b], settings), settings)
        self.assertEqual(self.read(self.out("summaryTable.txt")), "Statistics\ta\tb\t\nOriginal reads\t4.0\t6.0\t\n")

    def test_the_batch_runs_each_sample_through_it(self):
        seen = []
        real = rfp.filter_one

        def spy(pair, codes, settings, log=print, statistics=None):
            seen.append(pair)
            return real(pair, codes, settings, log, statistics)
        rfp.filter_one = spy
        self.addCleanup(setattr, rfp, "filter_one", real)
        a, b = self.pair("a"), self.pair("b", read1=CUT_1)
        self.run_batch([a, b])
        self.assertEqual(seen, [a, b])

class TheInputsAreCheckedFirst(Batch):
    """Today's five checks before a run (#133 decision 3), with today's dialog and detail text."""

    def problems(self, pairs=None, **overrides):
        pairs = [self.pair("a")] if pairs is None else pairs
        return [(p.text, p.detail) for p in rfp.check_inputs(pairs, self.settings(**overrides))]

    def test_good_inputs(self):
        self.assertEqual(self.problems(), [])

    def test_a_blank_output_folder_is_no_folder(self):
        # #150: the entry's placeholder isn't text, so "" (or spaces) is the only "no folder".
        for blank in ("", "   "):
            with self.subTest(batch_dir=blank):
                self.assertEqual([t for t, _ in self.problems(batch_dir=blank)], ["An output folder should be selected."])
        self.assertEqual(self.problems(batch_dir="results"), [])

    def test_no_files(self):
        self.assertEqual(self.problems(pairs=[]), [(
            "No fastq files has been selected.",
            "You should select at least one paired end reads dataset.\n ")])

    def test_no_output_folder(self):
        self.assertEqual(self.problems(batch_dir=""), [(
            "An output folder should be selected.",
            "You should open the folder where all the produced output files will be saved")])

    def test_recoding_without_a_table(self):
        self.assertEqual(self.problems(name_recoding=True), [(
            "A valid recoding table should be provided",
            "It seems like you chose to recode the your sequencing data filenames but you did not provide any "
            "recoding table file.\n You should select a file reporting two tab separated columns (see manual) ")])
        self.assertEqual(self.problems(recoding_file=""), [])   # recoding off: no table needed

    def test_adapters_with_other_than_acgt(self):
        expected = [("One of the adapter contains non-canonical DNA bases",
                     "Only bases A, G, C and T are allowed in the adapter string ")]
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCN", adapter2="AGATCG"), expected)
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCG", adapter2="agat cgg"), expected)
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCGGAAGAGC", adapter2="agatcggaagagc"), [])

    def test_only_one_adapter(self):
        # #288: it was ignored, with no message, and trim_galore detected the adapter.
        expected = [("Only one adapter was given",
                     "Give both, or leave both blank to let Trim Galore detect them. If they are the same, "
                     "enter it twice.")]
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCGGAAGAGC"), expected)
        self.assertEqual(self.problems(trimming=True, adapter2="AGATCGGAAGAGC"), expected)

    def test_an_adapter_under_6_bases(self):
        # #288: ignored too, with the other one.
        expected = [("An adapter is too short",
                     "An adapter needs at least 6 bases: a shorter one also matches real sequence by chance.")]
        self.assertEqual(self.problems(trimming=True, adapter1="AGATC", adapter2="AGATCGGAAGAGC"), expected)
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCGGAAGAGC", adapter2="AGATC"), expected)
        self.assertEqual(self.problems(trimming=True, adapter1="AGATCG", adapter2="AGATCT"), [])

    def test_no_adapters_are_detected_so_fine(self):
        self.assertEqual(self.problems(trimming=True), [])

    def test_adapters_dont_matter_without_trimming(self):
        for adapters in (dict(adapter1="AGATCN"), dict(adapter1="AGATCGGAAGAGC"), dict(adapter1="ACG", adapter2="ACG")):
            with self.subTest(**adapters):
                self.assertEqual(self.problems(**adapters), [])

    def test_host_removal_without_an_index(self):
        self.assertEqual(self.problems(host_removal=True), [(
            "A valid bowtie2 index for the human reference genome should be specified",
            "It seems like you chose to remove the human reads but no bowtie2 index for the human reference "
            "genome was specified. Please select the file ending with the suffix \".rev.1.bt2\" ")])

    def test_all_problems_are_listed_in_order(self):
        texts = [t for t, _ in self.problems(pairs=[], batch_dir="", host_removal=True)]
        self.assertEqual(texts, ["No fastq files has been selected.", "An output folder should be selected.",
                                 "A valid bowtie2 index for the human reference genome should be specified"])

    def test_filter_batch_raises_before_anything_runs_or_is_written(self):
        with self.assertRaises(ValueError) as caught:
            self.run_batch([self.pair("a")], host_removal=True, trimming=True, adapter1="XYZ")
        self.assertIn("non-canonical DNA bases", str(caught.exception))
        self.assertIn("bowtie2 index", str(caught.exception))
        self.assertFalse(os.path.exists(self.batch_dir))
        self.assertEqual(os.listdir(self.scratch), [])
        self.assertEqual(self.lines, [])


class TheRecodingTableIsCheckedFirst(Batch):
    """#146: with recoding on, a table that would crash the batch or fail samples late is a problem
    before anything runs. Only the rows for the selected files are checked for faults 3-6."""

    TEXTS = {1: "The recoding table can't be read",
             2: "Some lines of the recoding table have no tab",
             3: "Some selected files aren't in the recoding table",
             4: "Some new names in the recoding table aren't read 1 names",
             5: "Two selected samples get the same new name",
             6: "A selected file is listed twice in the recoding table with different new names"}

    def table(self, text):
        path = os.path.join(self.dir, "codes.txt")
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def check(self, pairs, table):
        """The table's problem from check_inputs (the only one), and filter_batch raising before
        anything runs or is written."""
        problems = rfp.check_inputs(pairs, self.settings(name_recoding=True, recoding_file=table))
        self.assertEqual(len(problems), 1, problems)
        with self.assertRaises(ValueError) as caught:
            self.run_batch(pairs, name_recoding=True, recoding_file=table)
        self.assertIn(problems[0].text, str(caught.exception))
        self.assertFalse(os.path.exists(self.batch_dir))
        self.assertEqual(os.listdir(self.scratch), [])
        self.assertEqual(self.lines, [])
        return problems[0]

    def test_1_a_table_that_cant_be_read(self):
        # Today: FileNotFoundError from the batch, which the window shows as a crash.
        missing = os.path.join(self.dir, "nope.txt")
        problem = self.check([self.pair("a")], missing)
        self.assertEqual(problem.text, self.TEXTS[1])
        self.assertIn(missing, problem.detail)
        self.assertIn("No such file", problem.detail)

    def test_2_lines_without_a_tab(self):
        # Today: IndexError from the batch.
        table = self.table("a_1.fastq\tp1_1.fastq\nb_1.fastq p2_1.fastq\n\njunk\n")
        problem = self.check([self.pair("a")], table)
        self.assertEqual(problem.text, self.TEXTS[2])
        self.assertIn("line 2", problem.detail)
        self.assertIn("line 4", problem.detail)
        self.assertNotIn("line 1:", problem.detail)

    def test_3_a_selected_file_not_in_the_table(self):
        # Today: KeyError in the sample, which fails in stage setup with no FAILED marker.
        table = self.table("a_1.fastq\tp1_1.fastq\n")
        problem = self.check([self.pair("a"), self.pair("b"), self.pair("c")], table)
        self.assertEqual(problem.text, self.TEXTS[3])
        self.assertIn("b_1.fastq", problem.detail)
        self.assertIn("c_1.fastq", problem.detail)
        self.assertNotIn("a_1.fastq", problem.detail)

    def test_4_a_new_name_that_isnt_a_read_1_name(self):
        # Today: get_prefix gives None and the sample fails with a TypeError, no FAILED marker.
        table = self.table("a_1.fastq\tpatient1.fastq\nb_1.fastq\tp2_1.fastq\n")
        problem = self.check([self.pair("a"), self.pair("b")], table)
        self.assertEqual(problem.text, self.TEXTS[4])
        self.assertIn("patient1.fastq", problem.detail)
        self.assertIn("_R1_001.fastq", problem.detail)   # the accepted endings

    def test_5_two_selected_samples_get_the_same_new_name(self):
        # Today: the second sample's outputs overwrite the first's.
        table = self.table("a_1.fastq\tp1_1.fastq\nb_1.fastq\tp1_R1_001.fastq\n")
        problem = self.check([self.pair("a"), self.pair("b")], table)
        self.assertEqual(problem.text, self.TEXTS[5])
        self.assertIn("a_1.fastq", problem.detail)
        self.assertIn("b_1.fastq", problem.detail)
        self.assertIn("p1", problem.detail)

    def test_6_a_selected_file_listed_twice_with_different_names(self):
        # Today: the first row wins, silently.
        table = self.table("a_1.fastq\tp1_1.fastq\na_1.fastq\tp9_1.fastq\n")
        problem = self.check([self.pair("a")], table)
        self.assertEqual(problem.text, self.TEXTS[6])
        self.assertIn("p1_1.fastq", problem.detail)
        self.assertIn("p9_1.fastq", problem.detail)

    def test_a_blank_line_doesnt_end_the_table(self):
        # Today the rows after a blank line are ignored, so b fails with a KeyError.
        table = self.table("a_1.fastq\tp1_1.fastq\n\nb_1.fastq\tp2_1.fastq\n")
        pairs = [self.pair("a"), self.pair("b")]
        self.assertEqual(rfp.check_inputs(pairs, self.settings(name_recoding=True, recoding_file=table)), [])
        results = self.run_batch(pairs, name_recoding=True, recoding_file=table)
        self.assertEqual([(r.name, r.ok) for r in results], [("p1", True), ("p2", True)])

    def test_identical_repeats_and_other_rows_are_fine(self):
        table = self.table("a_1.fastq\tp1_1.fastq\n/x/a_1.fastq\tp1_1.fastq\n"
                           "a_2.fastq\tp1_2.fastq\nz_1.fastq\tnot a read name\ny_1.fastq\tp1_1.fastq\n")
        self.assertEqual(rfp.check_inputs([self.pair("a")], self.settings(name_recoding=True, recoding_file=table)), [])

    def test_several_faults_give_one_problem_listing_them_all(self):
        table = self.table("a_1.fastq\tpatient1.fastq\nb_1.fastq\tp1_1.fastq\nb_1.fastq\tp2_1.fastq\n")
        problems = rfp.check_inputs([self.pair("a"), self.pair("b"), self.pair("c")],
                                    self.settings(name_recoding=True, recoding_file=table))
        self.assertEqual(len(problems), 1)
        self.assertEqual(problems[0].text, self.TEXTS[3])   # the first kind of fault names it
        for name in ("c_1.fastq", "patient1.fastq", "p2_1.fastq"):
            self.assertIn(name, problems[0].detail)

    def test_with_recoding_off_the_table_isnt_read(self):
        self.assertEqual(rfp.check_inputs([self.pair("a")], self.settings(recoding_file="/nope")), [])


class NoReadsFileIsReplaced(Batch):
    """#287: a batch that would write a reads file that exists, or the same one for two samples, is
    refused before anything runs: every file stays as it was, byte for byte."""

    TEXT = "Some reads files would be overwritten"

    def pair(self, name, **kwargs):
        # Each sample's reads differ, with Illumina headers, which copying rewrites.
        reads = ["@%s %d:N:0:ACGT\nACGT\n+\nIIII\n" % (name, n) for n in (1, 2)]
        return super().pair(name, *reads)

    def files(self):
        return {os.path.join(folder, name): self.read(os.path.join(folder, name))
                for folder, _, names in os.walk(self.dir) for name in names}

    def recoding(self, text):
        path = os.path.join(self.dir, "codes.txt")
        with open(path, "w") as fh:
            fh.write(text)
        return dict(name_recoding=True, recoding_file=path)

    def refused(self, pairs, **overrides):
        """The one problem's detail lines, after checking that filter_batch refuses and changes nothing."""
        problems = rfp.check_inputs(pairs, self.settings(**overrides))
        self.assertEqual([p.text for p in problems], [self.TEXT])
        before = self.files()
        with self.assertRaises(ValueError) as caught:
            self.run_batch(pairs, **overrides)
        self.assertEqual(str(caught.exception), self.TEXT)
        self.assertEqual(self.files(), before)
        lines = problems[0].detail.split("\n")
        self.assertEqual(lines[-1], "Choose a new, empty output folder. Nothing was run.")
        return [line.strip() for line in lines[:-1] if line.strip()]

    def exists(self, *names):
        return ["Already in the output folder:"] + list(names)

    def test_1_the_reads_own_folder_with_neither_removal_nor_trimming(self):
        self.assertEqual(self.refused([self.pair("s")], batch_dir=self.reads, deduplication=True),
                         self.exists("s_1.fastq", "s_2.fastq"))

    def test_2_an_earlier_runs_output_selected_too(self):
        pairs = [self.pair("s"), self.pair("s_tr")]
        self.assertEqual(self.refused(pairs, batch_dir=self.reads, trimming=True),
                         self.exists("s_tr_1.fastq", "s_tr_2.fastq"))

    def test_3_two_names_swapped_by_recoding(self):
        pairs = [self.pair("s"), self.pair("z")]
        codes = self.recoding("s_1.fastq\tz_1.fastq\nz_1.fastq\ts_1.fastq\n")
        self.assertEqual(self.refused(pairs, batch_dir=self.reads, **codes),
                         self.exists("s_1.fastq", "s_2.fastq", "z_1.fastq", "z_2.fastq"))

    def test_4_recoding_to_the_name_of_reads_that_arent_selected(self):
        self.pair("other")
        codes = self.recoding("s_1.fastq\tother_1.fastq\n")
        self.assertEqual(self.refused([self.pair("s")], batch_dir=self.reads, **codes),
                         self.exists("other_1.fastq", "other_2.fastq"))

    def test_5_two_samples_that_would_write_the_same_file(self):
        pairs = [self.pair("s"), self.pair("s_dd")]
        self.assertEqual(self.refused(pairs, deduplication=True),
                         ["Written by two selected samples:", "s_dd_1.fastq: s and s_dd", "s_dd_2.fastq: s and s_dd"])

    def test_the_deduplicated_reads_count_too(self):
        self.pair("s_tr_dd")
        self.assertEqual(self.refused([self.pair("s")], batch_dir=self.reads, trimming=True, deduplication=True),
                         self.exists("s_tr_dd_1.fastq", "s_tr_dd_2.fastq"))

    def test_running_a_completed_batch_again_in_its_folder(self):
        pairs = [self.pair("s")]
        self.assertTrue(self.run_batch(pairs)[0].ok)
        self.assertEqual(self.refused(pairs), self.exists("s_1.fastq", "s_2.fastq"))

    def test_reads_in_the_output_folder_that_wouldnt_be_replaced_are_fine(self):
        pairs = [self.pair("s")]
        self.assertEqual(rfp.check_inputs(pairs, self.settings(batch_dir=self.reads, trimming=True)), [])
        self.assertEqual(rfp.check_inputs(pairs + [self.pair("s_tr")], self.settings(trimming=True)), [])

    def test_a_table_with_a_fault_is_the_only_problem(self):
        # The new names aren't known, so there is nothing to compare.
        problems = rfp.check_inputs([self.pair("s")], self.settings(batch_dir=self.reads, **self.recoding("x\n")))
        self.assertEqual([p.text for p in problems], ["Some lines of the recoding table have no tab"])


class AFailedSampleDeliversNoReads(Batch):
    """So it can be run again on its own in the same folder (#287)."""

    def setUp(self):
        super().setUp()
        from test_toolrunner import FakeInstall, toolrunner
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        # Writes the deduplicated pair (-o, -p), then fails for s2.
        self.inst.tool(toolrunner.TOOLS["fastuniq"][0], "fastuniq",
                       'cp tempReads_140875_1.fastq "$6"; cp tempReads_140875_2.fastq "$8"; '
                       'case "$6" in s2*) echo "out of memory" >&2; exit 1;; esac')

    def test_its_reads_arent_delivered_by_the_next_sample_and_it_runs_again(self):
        # s2 runs first ("2" sorts before "_"), and s's files were moved out as s*, s2's among them.
        s2, s = self.pair("s2"), self.pair("s")
        overrides = dict(deduplication=True, installation_directory=self.inst.dir)
        self.assertEqual([r.ok for r in self.run_batch([s2, s], **overrides)], [False, True])
        self.assertEqual(sorted(n for n in os.listdir(self.batch_dir) if n.endswith(".fastq")),
                         ["s_1.fastq", "s_2.fastq", "s_dd_1.fastq", "s_dd_2.fastq"])
        self.assertEqual(rfp.check_inputs([s2], self.settings(**overrides)), [])


class ReadRecodingTable(unittest.TestCase):
    """#146: the one parser, for check_inputs and the batch."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def table(self, text):
        path = os.path.join(self.dir, "codes.txt")
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def test_keys_are_the_first_columns_basename_values_every_new_name_in_order(self):
        codes, problems = rfp.read_recoding_table(self.table(
            "/reads/a_1.fastq\tp1_1.fastq\n\nb_1.fastq\tp2_1.fastq\textra\na_1.fastq\tp9_1.fastq\n"))
        self.assertEqual(problems, [])
        self.assertEqual(codes, {"a_1.fastq": ["p1_1.fastq", "p9_1.fastq"], "b_1.fastq": ["p2_1.fastq"]})

    def test_trailing_whitespace_and_windows_line_ends_are_dropped(self):
        codes, _ = rfp.read_recoding_table(self.table("a_1.fastq\tp1_1.fastq  \r\n"))
        self.assertEqual(codes, {"a_1.fastq": ["p1_1.fastq"]})

    def test_lines_without_a_tab_are_problems_by_line_number(self):
        codes, problems = rfp.read_recoding_table(self.table("a_1.fastq\tp1_1.fastq\nnope\n"))
        self.assertEqual(codes, {"a_1.fastq": ["p1_1.fastq"]})
        self.assertEqual(problems, ["line 2 has no tab: nope"])

    def test_a_table_that_cant_be_read(self):
        codes, problems = rfp.read_recoding_table(os.path.join(self.dir, "nope.txt"))
        self.assertIsNone(codes)
        self.assertEqual(len(problems), 1)
        self.assertIn("No such file", problems[0])


class SharedPrefix(unittest.TestCase):
    """get_prefix moved out of the window into utils/readpairs.py (#133; genotyping's copy is #134)."""

    def test_the_four_name_patterns(self):
        import readpairs
        for name, prefix in (("/x/s1_1.fastq", "s1"), ("/x/s2_R1_001.fastq", "s2"), ("s3_1.fq", "s3"),
                             ("s4_R1_001.fq", "s4")):
            with self.subTest(name=name):
                self.assertEqual(readpairs.get_prefix(name), prefix)
        self.assertIsNone(readpairs.get_prefix("s5.fastq"))


if __name__ == "__main__":
    unittest.main()


class EveryMessageGoesToTheLog(unittest.TestCase):
    def test_the_only_print_is_the_batch_summary(self):
        # #399: messages go through log, which the window shows and run_pipeline prints; "Average coverage for"
        # and "Performing trim_galore" were print()ed, so the window never showed them.
        import ast
        with open(os.path.join(REPO, "src", "scripts", "utils", "readsfilteringpipeline.py")) as fh:
            tree = ast.parse(fh.read())
        prints = [ast.unparse(node) for node in ast.walk(tree) if isinstance(node, ast.Call)
                  and isinstance(node.func, ast.Name) and node.func.id == "print"]
        self.assertEqual(prints, ["print(summary)"])


class TrimGaloreCalls(Batch):
    """How trim_galore is run. #200: `--paired` (it was `-paired`, which only Perl's option parser took). #215:
    Trim Galore 2.x needs no cutadapt, so no `--path_to_cutadapt`; and it writes a JSON report beside each text
    report, both deleted. Its own poly-G detection never decides (it switched on for a 4-colour MiSeq sample at
    0.02% of reads, and cut real G runs): #417, GRACy passes `--poly_g` or `--no_poly_g` per sample."""

    def setUp(self):
        super().setUp()
        from test_toolrunner import FakeInstall, toolrunner
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        self.calls = os.path.join(self.dir, "calls.txt")
        # Records its arguments and writes the trimmed pair and its reports as trim_galore 2.x names them.
        self.inst.tool(toolrunner.TOOLS["trim_galore"][0], "trim_galore",
                       'echo "$*" >> %s; '
                       'cp tempReads_140875_1.fastq tempReads_140875_1_val_1.fq; '
                       'cp tempReads_140875_2.fastq tempReads_140875_2_val_2.fq; '
                       'for m in 1 2; do touch tempReads_140875_$m.fastq_trimming_report.txt '
                       'tempReads_140875_$m.fastq_trimming_report.json; done' % self.calls)

    def trim_galore_args(self, **overrides):
        self.run_batch([self.pair("a")], trimming=True, installation_directory=self.inst.dir, **overrides)
        with open(self.calls) as fh:
            return [line.split() for line in fh]

    def test_the_reports_are_deleted(self):
        self.trim_galore_args()
        left = [name for name in os.listdir(self.scratch) + os.listdir(self.batch_dir) + os.listdir(self.caller)
                if "trimming_report" in name]
        self.assertEqual(left, [])

    def test_its_message_goes_to_the_log(self):
        # #399: it was print()ed, so the window never showed it.
        self.trim_galore_args()
        self.assertIn("Performing trim_galore", self.lines)

    def test_detected_adapters(self):
        (args,) = self.trim_galore_args()
        self.assertEqual(args[:2], ["--paired", "--no_poly_g"])
        self.assertNotIn("--path_to_cutadapt", args)

    def test_given_adapters(self):
        (args,) = self.trim_galore_args(adapter1="AGATCGGAAGAGC", adapter2="AGATCGGAAGAGC")
        self.assertEqual(args[:6], ["--paired", "--no_poly_g", "-a", "AGATCGGAAGAGC", "-a2", "AGATCGGAAGAGC"])

    # #417: GRACy decides poly-G trimming per sample (utils/polygdecision.py) and passes it on.
    TWO_COLOUR_1 = "@VH00001:330:X:1:1101:1:1000\nACGT\n+\nIIII\n@VH00001:330:X:1:1101:2:1000\nACGT\n+\nIIII\n"

    def poly_g_args(self, read1, **overrides):
        self.run_batch([self.pair("a", read1=read1)], trimming=True, installation_directory=self.inst.dir,
                       **overrides)
        with open(self.calls) as fh:
            return [line.split() for line in fh]

    def test_a_two_colour_sample_is_trimmed_of_its_poly_g_tails(self):
        (args,) = self.poly_g_args(self.TWO_COLOUR_1)
        self.assertEqual(args[:2], ["--paired", "--poly_g"])
        self.assertIn("Poly-G trimming on: two-colour sample (instrument VH00001)", self.lines)

    def test_with_given_adapters_too(self):
        (args,) = self.poly_g_args(self.TWO_COLOUR_1, adapter1="AGATCGGAAGAGC", adapter2="AGATCGGAAGAGC")
        self.assertEqual(args[:3], ["--paired", "--poly_g", "-a"])

    def test_the_setting_overrides_the_reads(self):
        (args,) = self.poly_g_args(self.TWO_COLOUR_1, poly_g="off")
        self.assertEqual(args[:2], ["--paired", "--no_poly_g"])
        self.assertIn("Poly-G trimming off: set to off, not decided from the reads", self.lines)

    def test_a_sample_judged_four_colour_is_not(self):
        (args,) = self.poly_g_args(GOOD_1)
        self.assertEqual(args[:2], ["--paired", "--no_poly_g"])
        self.assertIn("Poly-G trimming off: four-colour sample: instrument r1/1 not known, and 0.000% of the "
                      "first 2 reads end in a poly-G tail (under 0.1%)", self.lines)

    def test_the_shortest_adapters(self):
        (args,) = self.trim_galore_args(adapter1="AGATCG", adapter2="AGATCT")
        self.assertEqual(args[2:6], ["-a", "AGATCG", "-a2", "AGATCT"])

    def test_a_single_or_short_adapter_runs_nothing(self):
        # #288: each ran with the adapter detected, and nothing said so.
        for adapters in (dict(adapter1="AGATCGGAAGAGC"), dict(adapter2="AGATCGGAAGAGC"),
                         dict(adapter1="AGATC", adapter2="AGATCGGAAGAGC")):
            with self.subTest(**adapters):
                with self.assertRaises(ValueError):
                    self.trim_galore_args(**adapters)
                self.assertFalse(os.path.exists(self.calls))
                self.assertFalse(os.path.exists(self.batch_dir))
