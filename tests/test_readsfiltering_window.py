"""The reads filtering window is a thin layer over the headless pipeline (#133, ADR-0007), and runs it
off the GUI thread (#138, as #126 does for assembly).

Driven offscreen with `filter_batch` replaced by fakes, which run on the batch's worker thread. Needs
PyQt5 (the app env, src/condaApp); skipped where it isn't installed.
"""

import dataclasses
import importlib.util
import os
import shutil
import sys
import tempfile
import threading
import time
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WINDOW = os.path.join(REPO, "src", "scripts", "readsFiltering", "readsFilteringQt.py")
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import batch  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import heldbatch  # noqa: E402
from selectingfiles import SelectingFiles  # noqa: E402


def _load():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    spec = importlib.util.spec_from_file_location("readsFilteringQt_window", WINDOW)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


try:
    window = _load()
    _IMPORT_ERR = None
except Exception as exc:  # PyQt5 absent outside the app env (src/condaApp)
    window, _IMPORT_ERR = None, exc


INPUTS = ("runButton", "selectFilesButton", "numThreadsCombo", "humanReadsRemovalCheckbox",
          "adaptersTrimmingCheckbox", "sampleNameRecodingCheckbox", "readsDeduplicationCheckbox",
          "merlinReferenceAlignmentCheckbox", "adapter1Entry", "adapter2Entry", "recodingFileEntry",
          "recodingButton", "outputFolderEntry", "outputFolderButton", "bowtieIndexEntry", "bowtieIndexButton",
          "polyGCombo")


@unittest.skipUnless(window is not None, "readsFilteringQt not importable: %s" % _IMPORT_ERR)
class WindowTestCase(unittest.TestCase):
    """A window whose dialogs are recorded, not shown, and whose pipeline is a recorder."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        os.chdir(self.dir)
        self.addCleanup(os.environ.__setitem__, "PATH", os.environ.get("PATH", ""))
        self.dialogs = []

        def record(box):
            self.dialogs.append((box.icon(), box.windowTitle(), box.text(), box.detailedText()))
            return 0
        exec_ = window.QMessageBox.exec_
        window.QMessageBox.exec_ = record
        self.addCleanup(setattr, window.QMessageBox, "exec_", exec_)

        self.calls = []
        self.results = []

        def fake(pairs, settings, log=print, on_sample=None):
            self.calls.append((pairs, settings))
            for pair in pairs:
                on_sample(pair)
            return list(self.results)
        self.replace_batch(fake)

        self.app = window.QtWidgets.QApplication.instance() or window.QtWidgets.QApplication([])
        self.form = window.QtWidgets.QWidget()
        self.ui = window.Ui_Form()
        self.ui.setupUi(self.form, REPO + "/")

    def replace_batch(self, fake):
        real = window.readsfilteringpipeline.filter_batch
        window.readsfilteringpipeline.filter_batch = fake
        self.addCleanup(setattr, window.readsfilteringpipeline, "filter_batch", real)

    def select(self, *prefixes):
        """What the file dialog does when the pairs are picked."""
        self.ui.onlyfiles = [("/r/%s_1.fastq" % p, "/r/%s_2.fastq" % p) for p in prefixes]
        for p in prefixes:
            self.ui.selectedFilesArea.append(p)

    def wait_until(self, condition, timeout=10):
        """Run the GUI's event loop until `condition()` holds; fail after `timeout` seconds."""
        end = time.monotonic() + timeout
        while not condition():
            if time.monotonic() > end:
                self.fail("timed out waiting")
            self.app.processEvents()
            time.sleep(0.005)

    def press_run(self):
        """Press Run; if a batch started, wait for its end-of-batch dialog."""
        before = len(self.dialogs)
        self.ui.runTool(REPO + "/")
        if self.ui.batch is not None and self.ui.batch.running:
            self.wait_until(lambda: len(self.dialogs) > before)

    def inputs(self):
        return [getattr(self.ui, name).isEnabled() for name in INPUTS]


class ChoosingTheReads(SelectingFiles, WindowTestCase):
    """#145: the chosen files are paired by name; any file that can't be paired refuses the selection."""
    window = window


class TheWindowDelegates(WindowTestCase):

    def test_the_run_settings_come_from_the_widgets(self):
        self.select("a", "b")
        ui = self.ui
        ui.outputFolderEntry.setText("results")
        ui.numThreadsCombo.setCurrentText("6")
        ui.humanReadsRemovalCheckbox.setChecked(True)
        ui.adaptersTrimmingCheckbox.setChecked(True)
        ui.readsDeduplicationCheckbox.setChecked(False)
        ui.merlinReferenceAlignmentCheckbox.setChecked(True)
        ui.sampleNameRecodingCheckbox.setChecked(True)
        ui.adapter1Entry.setText("AGATCGGAAGAGC")
        ui.adapter2Entry.setText("AGATCGGAAGAGT")
        ui.bowtieIndexEntry.setText("/idx/human.rev.1.bt2")
        codes = os.path.join(self.dir, "codes.txt")   # a real table: it's checked before the run (#146)
        with open(codes, "w") as fh:
            fh.write("a_1.fastq\tpatientA_1.fastq\nb_1.fastq\tpatientB_1.fastq\n")
        ui.recodingFileEntry.setText(codes)
        self.press_run()

        self.assertEqual(len(self.calls), 1)
        pairs, settings = self.calls[0]
        self.assertEqual(pairs, [("/r/a_1.fastq", "/r/a_2.fastq"), ("/r/b_1.fastq", "/r/b_2.fastq")])
        # The scratch folder is the batch's own (#144); ItsOwnScratchFolder covers it.
        self.assertEqual(dataclasses.replace(settings, scratch_dir="-"), window.readsfilteringpipeline.RunSettings(
            threads=6, batch_dir="results", host_removal=True, name_recoding=True, trimming=True,
            deduplication=False, merlin_alignment=True, installation_directory=REPO + "/",
            scratch_dir="-", adapter1="AGATCGGAAGAGC", adapter2="AGATCGGAAGAGT",
            bowtie_index="/idx/human.rev.1.bt2", recoding_file=codes))

    def test_poly_g_trimming_is_auto_unless_set(self):
        # #417: auto lets GRACy decide per sample; On and Off force it.
        self.assertEqual(self.ui.polyGCombo.currentText(), "Auto")
        for text, value in (("Auto", "auto"), ("On", "on"), ("Off", "off")):
            with self.subTest(text=text):
                self.calls.clear()
                self.select("a")
                self.ui.outputFolderEntry.setText("results")
                self.ui.polyGCombo.setCurrentText(text)
                self.press_run()
                self.assertEqual(self.calls[0][1].poly_g, value)

    def test_a_bad_input_shows_the_first_problem_and_starts_no_batch(self):
        self.select("a")
        self.ui.humanReadsRemovalCheckbox.setChecked(True)   # and no index, and no output folder
        self.press_run()
        self.assertEqual(self.calls, [])
        self.assertIsNone(self.ui.batch)
        self.assertEqual(self.inputs(), [True] * len(INPUTS))
        self.assertEqual(self.dialogs, [(window.QMessageBox.Warning, "Warning", "An output folder should be selected.",
                                         "You should open the folder where all the produced output files will be saved")])

    def test_a_bad_recoding_table_is_a_warning_and_starts_no_batch(self):
        # #146: before, the batch read the table on its worker thread and crashed (Critical dialog).
        with open("codes.txt", "w") as fh:
            fh.write("other_1.fastq\tp1_1.fastq\n")
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.ui.sampleNameRecodingCheckbox.setChecked(True)
        self.ui.recodingFileEntry.setText(os.path.join(self.dir, "codes.txt"))
        self.press_run()
        self.assertEqual(self.calls, [])
        self.assertIsNone(self.ui.batch)
        self.assertEqual(len(self.dialogs), 1)
        icon, title, text, detail = self.dialogs[0]
        self.assertEqual((icon, title, text),
                         (window.QMessageBox.Warning, "Warning", "Some selected files aren't in the recoding table"))
        self.assertIn("a_1.fastq: not in the table", detail)

    def test_reads_that_would_be_overwritten_are_a_warning_and_start_no_batch(self):
        # #287: the output folder is the reads' own, with only deduplication ticked.
        for mate in (1, 2):
            open("a_%d.fastq" % mate, "w").close()
        self.select("a")
        self.ui.outputFolderEntry.setText(self.dir)
        self.ui.readsDeduplicationCheckbox.setChecked(True)
        self.press_run()
        self.assertEqual(self.calls, [])
        self.assertIsNone(self.ui.batch)
        self.assertEqual(len(self.dialogs), 1)
        icon, title, text, detail = self.dialogs[0]
        self.assertEqual((icon, title, text),
                         (window.QMessageBox.Warning, "Warning", "Some reads files would be overwritten"))
        self.assertIn("a_1.fastq", detail)
        self.assertIn("Choose a new, empty output folder. Nothing was run.", detail)

    def test_no_files_selected(self):
        self.ui.outputFolderEntry.setText("results")
        self.press_run()
        self.assertEqual(self.calls, [])
        self.assertEqual(self.dialogs[0][2], "No fastq files has been selected.")

    def finished(self, results):
        self.results = results
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.press_run()
        self.assertEqual(len(self.dialogs), 1)
        icon, title, text, _ = self.dialogs[0]
        self.assertEqual(title, "Reads filtering finished")
        self.assertEqual(text, batch.format_summary(results))
        return icon

    def test_a_clean_batch_is_information(self):
        self.assertEqual(self.finished([batch.SampleResult("a", ok=True)]), window.QMessageBox.Information)

    def test_a_failed_sample_makes_it_a_warning(self):
        failed = batch.SampleResult("a", ok=False, stage="input check", reason="bad reads", marker="/o/a_FAILED")
        self.assertEqual(self.finished([failed]), window.QMessageBox.Warning)

    def test_warnings_alone_keep_todays_information_icon(self):
        # Today's rule is all(r.ok ...): unlike assembly's, warnings don't make it a Warning (#138 decision 1).
        self.assertEqual(self.finished([batch.SampleResult("a", ok=True, warnings=["w"])]),
                         window.QMessageBox.Information)


class ItsOwnScratchFolder(WindowTestCase):
    """#144: the pipeline deletes *.bam and moves <sample>* files out of its scratch folder, so the window
    gives each batch a fresh one inside the output folder, never the folder GRACy was started from."""

    def setUp(self):
        super().setUp()
        self.mine = {"keep.bam": "mine", "a_notes.txt": "mine too"}   # the user's files where GRACy started
        for name, text in self.mine.items():
            with open(name, "w") as f:
                f.write(text)
        self.seen = []

    def run_batch(self, then=None):
        def fake(pairs, settings, log=print, on_sample=None):
            scratch = settings.scratch_dir
            self.seen.append((scratch, os.path.isdir(scratch), os.listdir(scratch)))
            for name in ("a.bam", "a_tmp.fastq"):
                with open(os.path.join(scratch, name), "w") as f:
                    f.write("x")
            if then:
                then()
            return [batch.SampleResult("a", ok=True)]
        self.replace_batch(fake)
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.press_run()
        self.assertEqual(len(self.seen), 1)
        return self.seen[0][0]

    def assert_start_folder_untouched(self):
        self.assertEqual(sorted(os.listdir(self.dir)), sorted(list(self.mine) + ["results"]))
        for name, text in self.mine.items():
            with open(os.path.join(self.dir, name)) as f:
                self.assertEqual(f.read(), text)

    def test_it_is_a_fresh_folder_inside_the_output_folder(self):
        scratch = self.run_batch()
        _, existed, contents = self.seen[0]
        self.assertTrue(existed)
        self.assertEqual(contents, [])
        self.assertTrue(os.path.isabs(scratch))
        self.assertEqual(os.path.dirname(scratch), os.path.join(os.path.realpath(self.dir), "results"))
        self.assertNotEqual(os.path.realpath(scratch), os.path.realpath(self.dir))

    def test_it_is_gone_when_the_batch_finishes_and_the_start_folder_is_untouched(self):
        scratch = self.run_batch()
        self.assertEqual(self.dialogs[0][1], "Reads filtering finished")
        self.assertFalse(os.path.exists(scratch))
        self.assertEqual(os.listdir(os.path.join(self.dir, "results")), [])
        self.assert_start_folder_untouched()

    def test_it_is_gone_after_a_crash_too(self):
        def boom():
            raise RuntimeError("boom")
        scratch = self.run_batch(then=boom)
        self.assertEqual(self.dialogs[0][1], "Reads filtering stopped")
        self.assertFalse(os.path.exists(scratch))
        self.assert_start_folder_untouched()

    def test_the_working_folder_is_still_where_gracy_started(self):
        self.run_batch()
        self.assertEqual(os.path.realpath(os.getcwd()), os.path.realpath(self.dir))


class TheWindowStaysResponsive(WindowTestCase):
    """#138: the batch runs off the GUI thread, so the window repaints and answers while it runs."""

    def test_a_timer_keeps_firing_during_the_batch(self):
        ticks = []
        timer = window.QtCore.QTimer()
        timer.timeout.connect(lambda: ticks.append(1))
        timer.start(10)
        self.addCleanup(timer.stop)
        during = []

        def slow(pairs, settings, log=print, on_sample=None):
            start = len(ticks)
            time.sleep(0.5)
            during.append(len(ticks) - start)
            return [batch.SampleResult("a", ok=True)]
        self.replace_batch(slow)
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.press_run()
        self.assertGreater(during[0], 5)

    def test_log_lines_and_the_current_sample_arrive_in_order(self):
        seen = []
        self.ui.logTextArea.textChanged.connect(
            lambda: seen.append(("log", self.ui.logTextArea.toPlainText().splitlines()[-1])))
        self.ui.selectedFilesArea.textChanged.connect(
            lambda: seen.append(("pair", self.ui.selectedFilesArea.toPlainText())))

        def chatty(pairs, settings, log=print, on_sample=None):
            for pair in pairs:
                on_sample(pair)
                name = os.path.basename(pair[0])[:-len("_1.fastq")]
                for i in range(200):
                    log("%s line %d" % (name, i))
            return [batch.SampleResult("a", ok=True), batch.SampleResult("b", ok=True)]
        self.replace_batch(chatty)
        self.select("a", "b")
        self.ui.outputFolderEntry.setText("results")
        seen.clear()
        self.press_run()

        logged = [text for kind, text in seen if kind == "log"]
        self.assertEqual(logged, ["%s line %d" % (p, i) for p in "ab" for i in range(200)])
        marks = [(kind, text) for kind, text in seen if kind == "pair" and "<---" in text]
        self.assertEqual(marks[-1][1], "a\nb  <--- ")
        self.assertLess(seen.index(marks[-1]), seen.index(("log", "b line 0")))
        self.assertGreater(seen.index(marks[-1]), seen.index(("log", "a line 199")))


class DuringABatch(WindowTestCase):
    """#138: a batch that waits, on its own thread, until the test lets it finish."""

    def setUp(self):
        super().setUp()
        self.started, self.release = threading.Event(), threading.Event()
        self.addCleanup(heldbatch.release_and_wait, self)   # #207: the batch ends while the window exists

        def held(pairs, settings, log=print, on_sample=None):
            self.started.set()
            self.release.wait(10)
            return [batch.SampleResult("a", ok=True)]
        self.replace_batch(held)
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.ui.runTool(REPO + "/")
        self.wait_until(self.started.is_set)

    def finish(self):
        self.release.set()
        self.wait_until(lambda: self.dialogs)

    def test_every_input_is_disabled_and_run_says_running(self):
        self.assertEqual(dict(zip(INPUTS, self.inputs())), dict.fromkeys(INPUTS, False))
        self.assertEqual(self.ui.runButton.text(), "Running…")
        self.finish()

    def test_closing_is_refused_until_it_finishes(self):
        self.form.show()
        self.assertFalse(self.form.close())
        self.assertTrue(self.form.isVisible())
        self.assertEqual(len(self.dialogs), 1)
        icon, title, text, _ = self.dialogs[0]
        self.assertEqual((icon, text), (window.QMessageBox.Information, window.qtbatch.CLOSE_REFUSED))
        self.release.set()
        self.wait_until(lambda: len(self.dialogs) == 2)
        self.assertTrue(self.form.close())

    def test_the_inputs_come_back_when_it_finishes(self):
        self.finish()
        self.assertEqual(self.inputs(), [True] * len(INPUTS))
        self.assertEqual(self.ui.runButton.text(), "Run")
        self.assertEqual(self.dialogs[0][:2], (window.QMessageBox.Information, "Reads filtering finished"))


class APipelineCrash(WindowTestCase):
    """#138: an exception escaping the pipeline is a bug; the window says so instead of hanging."""

    def test_it_is_reported_and_the_window_can_be_used_again(self):
        def broken(pairs, settings, log=print, on_sample=None):
            log("first sample done")
            raise RuntimeError("boom")
        self.replace_batch(broken)
        self.select("a")
        self.ui.outputFolderEntry.setText("results")
        self.press_run()

        self.assertEqual([d[:3] for d in self.dialogs], [(
            window.QMessageBox.Critical, "Reads filtering stopped",
            "Reads filtering stopped unexpectedly. Samples that had finished keep their results; see the log "
            "for details.")])
        log = self.ui.logTextArea.toPlainText()
        self.assertIn("first sample done", log)
        self.assertIn("Reads filtering stopped: RuntimeError: boom", log)
        self.assertIn("Traceback (most recent call last)", log)
        self.assertEqual(self.inputs(), [True] * len(INPUTS))
        self.assertEqual(self.ui.runButton.text(), "Run")


@unittest.skipUnless(window is not None, "readsFilteringQt not importable: %s" % _IMPORT_ERR)
class CtrlCInTheTerminal(unittest.TestCase):
    """#138: the window can't be closed mid-batch, so Ctrl-C in the terminal must still end GRACy."""

    def test_it_ends_the_module(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from test_module_scaling import open_window
        self.assertTrue(open_window("readsFiltering/readsFilteringQt.py")["ctrl_c_ends_it"])


class TheWindowRunsNoPipelineItself(unittest.TestCase):
    """Source-level: the steps live in the pipeline module now."""

    def test_no_tool_runs_in_the_window(self):
        with open(WINDOW) as fh:
            src = fh.read()
        for needle in ("runner.run(", "ToolRunner", "check_pair(", "align_pe(", "plt.", "savefig",
                       "def plotCoveragePlot", "def getPrefix", "summaryTable", "repaint()"):
            self.assertNotIn(needle, src)


if __name__ == "__main__":
    unittest.main()
