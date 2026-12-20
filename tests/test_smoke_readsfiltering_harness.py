"""Fast tests for the reads-filtering smoke harness's pure parts (tests/harness/smoke_readsfiltering.py), #69.

Thresholds were fixed before the first real run was examined:
  read counts never increase from step to step;
  host removal (a 10 kb Merlin window, 4.2% of the genome) removes 2-8% of reads;
  renaming is applied (sampleA/sampleB, never the original names);
  Merlin alignment of the original reads: >= 95% of the genome covered, >= 90% of reads mapping.
#76 (fixed before its first real run): the "original reads" rows describe the raw reads, so the original
reads mapping to Merlin exceed the filtered reads mapping by >= 90% of the reads removed as host (the
host is a Merlin window); the filtered rows exist; every percentage uses its own count's denominator.
"""

import shutil
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "tests" / "harness" / "smoke_readsfiltering.py"


def load():
    import importlib.util
    spec = importlib.util.spec_from_file_location("smoke_readsfiltering", str(HARNESS))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ROWS = ["Original reads", "Number Reads after host reads removal", "Percentage Reads after host reads removal",
        "Number Reads after adaptor trimming", "Percentage Reads after adaptor trimming",
        "Number Reads after deduplication", "Percentage Reads after deduplication",
        "Merlin coverage for original reads", "Number Original reads mapping to Merlin",
        "Percentage Original reads mapping to Merlin", "Number of bases covered by original reads",
        "Percentage of bases covered by original reads",
        "Merlin coverage for reads after host reads removal and adaptor trimming",
        "Number of reads after host reads removal and adaptor trimming mapping to Merlin",
        "Percentage of reads after host reads removal and adaptor trimming mapping to Merlin",
        "Number of bases covered by reads after host reads removal and adaptor trimming",
        "Percentage of bases covered by reads after host reads removal and adaptor trimming",
        "Merlin coverage for deduplicated reads", "Number of deduplicated reads mapping to Merlin",
        "Percentage of deduplicated reads mapping to Merlin", "Number of bases covered by deduplicated reads",
        "Percentage of bases covered by deduplicated reads"]
ORIGINAL_MAPPED, FILTERED_MAPPED, DEDUP_MAPPING_PCT = 8, 13, 19


def table(samples, rows=ROWS):
    """samples: {name: [values in rows order]} -> summaryTable.txt text (the module's layout)."""
    names = list(samples)
    out = "Statistics\t" + "".join(n + "\t" for n in names) + "\n"
    for i, row in enumerate(rows):
        out += row + "\t" + "".join(str(samples[n][i]) + "\t" for n in names) + "\n"
    return out


def good():
    # 4,200 reads removed as host, all of them Merlin reads: the original reads map 4,200 more.
    return [100000, 95800, "95.80", 95700, "95.70", 95000, "95.00",
            50.0, 99900, "99.90", 235000, "99.73",      # original reads (denominator 100,000)
            48.0, 95700, "100.00", 235000, "99.73",     # after host removal + trimming (95,700)
            47.5, 95000, "100.00", 235000, "99.73"]     # deduplicated (95,000)


PLOT = """
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig = plt.figure()
plt.plot([1, 2, 3])
fig.savefig(%r, format="pdf")
"""


class PlotDates(unittest.TestCase):
    """#238: matplotlib stamps a PDF with its creation time, and the time zone's suffix differs by
    machine (`+01'00'` in a zone with daylight saving, even in winter; `Z` in UTC), which shifts every
    byte offset after it, so a runner's PDFs never matched the golden. The harness fixes the date with
    SOURCE_DATE_EPOCH, so the PDFs are byte-identical in any time zone."""

    def test_the_wrapper_fixes_the_plot_date(self):
        self.assertRegex((REPO / "tests" / "harness" / "smoke_readsfiltering.sh").read_text(),
                         r"(?m)^export SOURCE_DATE_EPOCH=\d+$")

    def test_a_fixed_date_gives_the_same_pdf_in_any_time_zone(self):
        import os
        import subprocess
        import sys
        d = Path(tempfile.mkdtemp(prefix="pdfdate_"))
        self.addCleanup(shutil.rmtree, str(d))
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("needs matplotlib (the app env, src/condaApp)")
        pdfs = []
        for tz in ("UTC", "Europe/London"):
            out = d / ("%s.pdf" % tz.replace("/", "_"))
            env = dict(os.environ, TZ=tz, SOURCE_DATE_EPOCH="0", MPLBACKEND="Agg")
            subprocess.run([sys.executable, "-c", PLOT % str(out)], env=env, check=True)
            pdfs.append(out.read_bytes())
        self.assertEqual(pdfs[0], pdfs[1])


class SummaryTable(unittest.TestCase):

    def setUp(self):
        self.h = load()
        self.d = Path(tempfile.mkdtemp(prefix="rf_sum_"))
        self.addCleanup(shutil.rmtree, str(self.d))

    def check(self, samples):
        (self.d / "summaryTable.txt").write_text(table(samples))
        return self.h.check_summary(self.d / "summaryTable.txt", self.h.SAMPLE_NAMES)

    def test_parses_the_module_layout(self):
        (self.d / "summaryTable.txt").write_text(table({"sampleA": good()}))
        t = self.h.read_summary(self.d / "summaryTable.txt")
        self.assertEqual(t["sampleA"]["Original reads"], 100000.0)

    def test_accepts_a_plausible_table(self):
        self.assertEqual(self.check({"sampleA": good(), "sampleB": good()}), [])

    def test_counts_must_not_increase(self):
        bad = good()
        bad[5] = 96000                                   # more reads after dedup than after trimming
        self.assertTrue(any("increase" in p for p in self.check({"sampleA": good(), "sampleB": bad})))

    def test_host_removal_must_remove_two_to_eight_percent(self):
        none_removed = good()
        none_removed[1] = 100000
        self.assertTrue(any("host" in p for p in self.check({"sampleA": none_removed, "sampleB": good()})))
        too_many = good()
        too_many[1] = 80000
        self.assertTrue(any("host" in p for p in self.check({"sampleA": too_many, "sampleB": good()})))

    def test_merlin_alignment_thresholds(self):
        low = good()
        low[10] = 212000                                 # 90% of Merlin's 235,646 bases covered
        self.assertTrue(any("covered" in p for p in self.check({"sampleA": low, "sampleB": good()})))
        low = good()
        low[8], low[9] = 85000, "85.00"                  # 85% of reads mapping
        self.assertTrue(any("mapping" in p for p in self.check({"sampleA": low, "sampleB": good()})))

    def test_original_rows_must_describe_the_original_reads(self):
        """#76: the old module aligned the filtered reads and called them original."""
        old = good()
        old[ORIGINAL_MAPPED], old[ORIGINAL_MAPPED + 1] = 95700, "95.70"
        self.assertTrue(any("original" in p for p in self.check({"sampleA": old, "sampleB": good()})))

    def test_filtered_rows_are_required(self):
        rows = [r for r in ROWS if "adaptor trimming mapping" not in r]
        values = [v for r, v in zip(ROWS, good()) if "adaptor trimming mapping" not in r]
        (self.d / "summaryTable.txt").write_text(table({"sampleA": values, "sampleB": values}, rows))
        problems = self.h.check_summary(self.d / "summaryTable.txt", self.h.SAMPLE_NAMES)
        self.assertTrue(any("missing" in p for p in problems), problems)

    def test_each_percentage_uses_its_own_count(self):
        """#76: the deduplicated reads' mapping percentage divided by the ORIGINAL read count."""
        old = good()
        old[DEDUP_MAPPING_PCT] = "95.00"                 # 95,000 / 100,000 instead of / 95,000
        self.assertTrue(any("Percentage of deduplicated reads mapping" in p
                            for p in self.check({"sampleA": old, "sampleB": good()})))
        bad = good()
        bad[2] = "95.79"
        self.assertTrue(any("host reads removal" in p for p in self.check({"sampleA": bad, "sampleB": good()})))

    def test_renaming_must_be_applied(self):
        self.assertTrue(any("sample" in p for p in self.check({"merlin": good(), "merlinVar": good()})))


class Inputs(unittest.TestCase):

    def setUp(self):
        self.h = load()
        self.d = Path(tempfile.mkdtemp(prefix="rf_in_"))
        self.addCleanup(shutil.rmtree, str(self.d))

    def test_host_is_the_fixed_10kb_merlin_window(self):
        path = self.h.write_host_fasta(self.d)
        lines = path.read_text().splitlines()
        ref = "".join(l.strip() for l in (REPO / "data" / "merlinReference" / "hcmv_genome.fasta").read_text().splitlines()
                      if not l.startswith(">"))
        self.assertEqual(lines[0], ">host_window_100001_110000")
        self.assertEqual(lines[1], ref[100000:110000])

    def test_recoding_table_renames_both_samples_by_read1_filename(self):
        text = self.h.write_recoding_table(self.d).read_text()
        self.assertEqual(text, "merlin_1.fastq\tsampleA_1.fastq\nmerlinVar_1.fastq\tsampleB_1.fastq\n")


class Fingerprint(unittest.TestCase):

    def plots(self, folder, date, ids, y="10"):
        folder.mkdir()
        (folder / "s_covPlot.svg").write_text(
            '<dc:date>%s</dc:date>\n<path id="%s" d="M 0 %s"/>\n<use xlink:href="#%s" x="1"/>\n'
            '<clipPath id="%s"><rect/></clipPath>\n' % (date, ids[0], y, ids[0], ids[1]))
        (folder / "s_covPlot.eps").write_text("%%!PS\n%%%%CreationDate: %s\n0 %s moveto\n" % (date, y))
        (folder / "s_covPlot.pdf").write_bytes(b"%%PDF-1.4\n<< /CreationDate (D:%s) >>\nstream 0 %s\n" % (date.encode(), y.encode()))

    def test_plot_dates_and_svg_ids_are_ignored_but_content_is_not(self):
        h = load()
        root = Path(tempfile.mkdtemp(prefix="rf_fp_"))
        self.addCleanup(shutil.rmtree, str(root))
        self.plots(root / "a", "20261205142831", ("mad228d3bb3", "p1a2b3c4d5e"))
        self.plots(root / "b", "20261205142952", ("m0123456789", "pfedcba9876"))
        self.assertEqual(h.fingerprints(root / "a"), h.fingerprints(root / "b"))
        self.plots(root / "c", "20261205142952", ("m0123456789", "pfedcba9876"), y="11")
        fa, fc = h.fingerprints(root / "a"), h.fingerprints(root / "c")
        self.assertEqual([k for k in fa if fa[k] != fc[k]], ["s_covPlot.eps", "s_covPlot.pdf", "s_covPlot.svg"])

    def test_the_summary_tables_columns_are_compared_in_sample_order(self):
        # #145: through the window the samples run in its order (by read-1 path, so merlinVar's
        # sampleB first); the golden's table has sampleA first. A value moved is still a change.
        h = load()
        root = Path(tempfile.mkdtemp(prefix="rf_sum_"))
        self.addCleanup(shutil.rmtree, str(root))
        tables = {"ab": "Statistics\tsampleA\tsampleB\t\nOriginal reads\t200000.0\t200000.0\t\n"
                        "Number Reads after host reads removal\t191242.0\t191388.0\t\n",
                  "ba": "Statistics\tsampleB\tsampleA\t\nOriginal reads\t200000.0\t200000.0\t\n"
                        "Number Reads after host reads removal\t191388.0\t191242.0\t\n",
                  "moved": "Statistics\tsampleB\tsampleA\t\nOriginal reads\t200000.0\t200000.0\t\n"
                           "Number Reads after host reads removal\t191242.0\t191388.0\t\n"}
        for name, text in tables.items():
            (root / name).mkdir()
            (root / name / "summaryTable.txt").write_text(text)
        fp = {name: h.fingerprints(root / name)["summaryTable.txt"] for name in tables}
        self.assertEqual(fp["ab"], fp["ba"])
        self.assertNotEqual(fp["ab"], fp["moved"])
        # Already in sample order (as every golden was recorded), the table is fingerprinted as it is.
        import hashlib
        self.assertEqual(fp["ab"], hashlib.sha256(tables["ab"].encode()).hexdigest())

    def test_a_change_in_binary_pdf_stream_bytes_is_detected(self):
        # 0x80 and 0x81 are both invalid UTF-8: a lossy UTF-8 decode would map both to U+FFFD
        h = load()
        root = Path(tempfile.mkdtemp(prefix="rf_pdf_"))
        self.addCleanup(shutil.rmtree, str(root))
        for name, byte in (("a", b"\x80"), ("b", b"\x81")):
            (root / name).mkdir()
            (root / name / "s_covPlot.pdf").write_bytes(b"%PDF-1.4\nstream " + byte + b" endstream\n")
        self.assertNotEqual(h.fingerprints(root / "a"), h.fingerprints(root / "b"))


class RunnerFilesAndFailover(unittest.TestCase):
    """#46: the command runner adds <sample>_logFile.txt, <sample>_tools.log and batch_summary.txt,
    none fingerprinted (the golden predates them); --with-failing-sample puts a sample bowtie2
    rejects first, which must fail alone, with a FAILED marker and no outputs or summary column."""

    def setUp(self):
        self.h = load()
        self.d = Path(tempfile.mkdtemp(prefix="rf_runner_"))
        self.addCleanup(shutil.rmtree, str(self.d))

    def test_runner_files_and_the_failed_sample_are_not_fingerprinted(self):
        (self.d / "summaryTable.txt").write_text("Statistics\tsampleA\t\n")
        before = self.h.fingerprints(self.d)
        (self.d / "sampleA_logFile.txt").write_text("\n12:00:01 OK bowtie2 (1.0 s)\n")
        (self.d / "sampleA_tools.log").write_text("=== 12:00:01 bowtie2 exit 0\n")
        (self.d / "batch_summary.txt").write_text("1 of 2 samples completed.\n")
        (self.d / "broken_FAILED").write_text("stage: host removal\n")
        self.assertEqual(self.h.fingerprints(self.d, skip=[self.h.BROKEN]), before)

    def test_recoding_table_keeps_the_broken_sample_name(self):
        text = self.h.write_recoding_table(self.d, failing=True).read_text()
        self.assertTrue(text.startswith("merlin_1.fastq\tsampleA_1.fastq\n"))
        self.assertIn("broken_1.fastq\tbroken_1.fastq\n", text)

    def test_broken_sample_has_exactly_one_short_quality_line_per_mate(self):
        pair = self.h.write_broken_sample(self.d)
        self.assertEqual([p.name for p in pair], ["broken_1.fastq", "broken_2.fastq"])
        for p in pair:
            lines = p.read_text().splitlines()
            short = [i for i in range(0, len(lines), 4) if len(lines[i + 3]) != len(lines[i + 1])]
            self.assertEqual(len(short), 1)

    def write(self, ok, failed):
        for s in ok:
            (self.d / (s + "_nh_tr_1.fastq")).write_text("@r\nA\n+\nI\n")
        for s in failed:
            (self.d / (s + "_FAILED")).write_text(
                "GRACy: this sample FAILED (now)\nstage: input check\nerror: FastqError: broken_1.fastq: "
                "record 501 has a quality line of length 140 but a sequence of length 150\n")
        (self.d / "batch_summary.txt").write_text("%d of %d samples completed.\n" % (len(ok), len(ok) + len(failed)))

    def test_batch_outcome(self):
        good = list(self.h.SAMPLE_NAMES)
        self.write(good, [self.h.BROKEN])
        self.assertEqual(self.h.check_batch(self.d, good, [self.h.BROKEN]), [])
        self.assertTrue(self.h.check_batch(self.d, good, []))
        (self.d / (self.h.BROKEN + "_covPlot.png")).write_bytes(b"x")
        self.assertTrue(any("output" in p for p in self.h.check_batch(self.d, good, [self.h.BROKEN])))

    def test_the_input_check_must_catch_the_broken_sample(self):
        """#86: before, bowtie2 rejected it at the original reads' Merlin alignment."""
        good = list(self.h.SAMPLE_NAMES)
        self.write(good, [self.h.BROKEN])
        (self.d / (self.h.BROKEN + "_FAILED")).write_text(
            "GRACy: this sample FAILED (now)\nstage: Merlin alignment (original reads)\ntool: bowtie2\n")
        self.assertTrue(any("input check" in p for p in self.h.check_batch(self.d, good, [self.h.BROKEN])))


DRIVE_HEADLESS = r"""
import json, sys
sys.path.insert(0, %(utils)r)
import importlib.util
from pathlib import Path
spec = importlib.util.spec_from_file_location("smoke_readsfiltering", %(harness)r)
h = importlib.util.module_from_spec(spec); spec.loader.exec_module(h)
import readsfilteringpipeline, batch
seen = {}
def fake(pairs, settings, log=print, on_sample=None):
    seen["pairs"] = [[Path(a).name, Path(b).name] for a, b in pairs]
    seen["settings"] = {k: getattr(settings, k) for k in settings.__dataclass_fields__}
    return []
readsfilteringpipeline.filter_batch = fake
h.prepare_inputs = lambda folder, failing=False: (Path(folder) / "host.rev.1.bt2", Path(folder) / "codes.txt")
h.write_broken_sample = lambda folder: (Path(folder) / "broken_1.fastq", Path(folder) / "broken_2.fastq")
seen["out"] = str(h.run_once(Path(%(run_dir)r), failing=%(failing)r))
seen["qt"] = sorted(m for m in sys.modules if m.startswith("PyQt"))
print(json.dumps(seen))
"""


class DrivesThePipelineHeadless(unittest.TestCase):
    """#133: the harness calls readsfilteringpipeline.filter_batch itself, with no window and no Qt."""

    def drive(self, failing):
        import json, subprocess, sys
        run_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, run_dir)
        code = DRIVE_HEADLESS % {"utils": str(REPO / "src" / "scripts" / "utils"), "harness": str(HARNESS),
                                 "run_dir": run_dir, "failing": failing}
        out = subprocess.run([sys.executable, "-c", code], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             universal_newlines=True)
        self.assertEqual(out.returncode, 0, out.stderr)
        return run_dir, json.loads(out.stdout.strip().splitlines()[-1])

    def test_the_smoke_settings_all_five_steps_on(self):
        run_dir, seen = self.drive(failing=False)
        self.assertEqual(seen["pairs"], [["merlin_1.fastq", "merlin_2.fastq"], ["merlinVar_1.fastq", "merlinVar_2.fastq"]])
        self.assertEqual(seen["settings"], {
            "threads": 4, "batch_dir": run_dir + "/output", "host_removal": True, "name_recoding": True,
            "trimming": True, "deduplication": True, "merlin_alignment": True,
            "installation_directory": str(REPO) + "/", "scratch_dir": run_dir + "/work",
            "adapter1": "", "adapter2": "", "poly_g": "auto", "bowtie_index": run_dir + "/inputs/host.rev.1.bt2",
            "recoding_file": run_dir + "/inputs/codes.txt"})
        self.assertEqual(seen["out"], run_dir + "/output")
        self.assertEqual(seen["qt"], [])

    def test_the_failing_sample_goes_first(self):
        _, seen = self.drive(failing=True)
        self.assertEqual(seen["pairs"][0], ["broken_1.fastq", "broken_2.fastq"])
        self.assertEqual(len(seen["pairs"]), 3)


class ThroughTheWindow(unittest.TestCase):
    """#138 --via-window: the batch runs through the real window, offscreen, on its worker thread."""

    def setUp(self):
        self.h = load()

    def window(self, **over):
        seen = {"dialog": ["Warning", "Reads filtering finished", "2 of 3 samples completed.\n..."],
                "ticks": 900, "max_gap": 0.2}
        seen.update(over)
        return seen

    def test_a_good_run_passes(self):
        self.assertEqual(self.h.check_window(self.window()), [])

    def test_no_dialog(self):
        self.assertIn("no end-of-batch dialog", self.h.check_window(self.window(dialog=None))[0])

    def test_the_wrong_dialog(self):
        for dialog in (["Information", "Reads filtering finished", "2 of 3 samples completed."],
                       ["Critical", "Reads filtering stopped", "Reads filtering stopped unexpectedly."],
                       ["Warning", "Reads filtering finished", "1 of 3 samples completed."]):
            with self.subTest(dialog=dialog):
                self.assertTrue(self.h.check_window(self.window(dialog=dialog)))

    def test_a_frozen_window(self):
        problems = self.h.check_window(self.window(max_gap=7.5))
        self.assertEqual(len(problems), 1)
        self.assertIn("7.5 s", problems[0])

    def test_it_needs_the_failing_sample(self):
        import contextlib, io
        err = io.StringIO()
        with contextlib.redirect_stderr(err), self.assertRaises(SystemExit):
            self.h.main(["--via-window"])
        self.assertIn("--with-failing-sample", err.getvalue())

    def test_the_window_gets_the_smoke_settings_and_reports_its_dialog(self):
        import importlib.util, json, os, subprocess, sys
        if not importlib.util.find_spec("PyQt5"):
            self.skipTest("needs PyQt5 (the app env, src/condaApp)")
        run_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, run_dir)
        code = (DRIVE_HEADLESS
                .replace("import json, sys", "import json, os, sys\nhere = os.getcwd()")
                .replace("seen = {}", "seen = {}; window = {}")
                .replace("failing=%(failing)r)", "failing=%(failing)r, window=window)")
                .replace("print(json.dumps(seen))",
                         "seen['window'] = window; seen['cwd_kept'] = os.getcwd() == here; print(json.dumps(seen))")
                # The window checks the recoding table before the batch (#146), so it must be real:
                # the harness's own.
                .replace('h.prepare_inputs = lambda folder, failing=False: (Path(folder) / "host.rev.1.bt2", '
                         'Path(folder) / "codes.txt")',
                         'def _inputs(folder, failing=False):\n'
                         '    Path(folder).mkdir(parents=True, exist_ok=True)\n'
                         '    return Path(folder) / "host.rev.1.bt2", h.write_recoding_table(folder, failing)\n'
                         'h.prepare_inputs = _inputs'))
        code = code % {"utils": str(REPO / "src" / "scripts" / "utils"), "harness": str(HARNESS),
                       "run_dir": run_dir, "failing": True}
        out = subprocess.run([sys.executable, "-c", code], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             universal_newlines=True, env=dict(os.environ, QT_QPA_PLATFORM="offscreen"))
        self.assertEqual(out.returncode, 0, out.stderr)
        seen = json.loads(out.stdout.strip().splitlines()[-1])
        # The same settings as the headless run: the window's widgets are set to the smoke settings.
        # Its scratch folder is its own, inside the output folder, not the work folder Run is
        # pressed from (#144).
        scratch = seen["settings"].pop("scratch_dir")
        self.assertTrue(scratch.startswith(run_dir + "/output/.scratch_readsfiltering_"), scratch)
        self.assertEqual(seen["settings"], {
            "threads": 4, "batch_dir": run_dir + "/output", "host_removal": True, "name_recoding": True,
            "trimming": True, "deduplication": True, "merlin_alignment": True,
            "installation_directory": str(REPO) + "/",
            "adapter1": "", "adapter2": "", "poly_g": "auto", "bowtie_index": run_dir + "/inputs/host.rev.1.bt2",
            "recoding_file": run_dir + "/inputs/recoding.tsv"})
        # The files are chosen through the window's own file dialog, given in reverse order, and the
        # window pairs them by name (#145), in read-1 path order: the reads folder before this
        # run's temp folder, and merlinVar_1 before merlin_1.
        self.assertEqual(seen["pairs"], [["merlinVar_1.fastq", "merlinVar_2.fastq"], ["merlin_1.fastq", "merlin_2.fastq"],
                                         ["broken_1.fastq", "broken_2.fastq"]])
        self.assertEqual(seen["window"]["samples_shown"], ["merlinVar", "merlin", "broken"])
        self.assertEqual(seen["out"], run_dir + "/output")
        self.assertEqual(seen["window"]["dialog"][:2], ["Information", "Reads filtering finished"])
        self.assertIn("PyQt5", " ".join(seen["qt"]))
        self.assertTrue(seen["cwd_kept"])


class TheStartFolderIsLeftAlone(unittest.TestCase):
    """#144: a --via-window run starts from a folder holding decoys of the kinds the pipeline used to
    delete or move (`*.bam`, `*.sam`, `<sample>*`, `coverage.txt`): every one must survive, in place."""

    def setUp(self):
        self.h = load()
        self.d = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, str(self.d))
        self.start, self.out = self.d / "start", self.d / "output"
        self.start.mkdir()
        self.out.mkdir()

    def test_the_decoys(self):
        self.assertEqual(sorted(self.h.DECOYS), ["coverage.txt", "keep.bam", "keep.sam", "sampleA_notes.txt"])
        self.h.write_decoys(self.start)
        self.assertEqual({p.name: p.read_bytes() for p in self.start.iterdir()}, self.h.DECOYS)

    def test_untouched_decoys_pass(self):
        self.h.write_decoys(self.start)
        self.assertEqual(self.h.check_start_folder(self.start, self.out), [])

    def test_deleted_moved_or_changed_decoys_fail(self):
        self.h.write_decoys(self.start)
        (self.start / "keep.bam").unlink()
        (self.start / "sampleA_notes.txt").rename(self.out / "sampleA_notes.txt")
        (self.start / "coverage.txt").write_bytes(b"changed")
        problems = self.h.check_start_folder(self.start, self.out)
        self.assertEqual(len(problems), 3, problems)
        joined = "\n".join(problems)
        for name in ("keep.bam", "sampleA_notes.txt", "coverage.txt"):
            self.assertIn(name, joined)
        self.assertIn("moved into the output folder", joined)

    def test_a_scratch_folder_left_in_the_output_fails(self):
        self.h.write_decoys(self.start)
        (self.out / ".scratch_readsfiltering_abc").mkdir()
        problems = self.h.check_start_folder(self.start, self.out)
        self.assertEqual(len(problems), 1)
        self.assertIn(".scratch_readsfiltering_abc", problems[0])

    def test_check_window_reports_them(self):
        seen = {"dialog": ["Warning", "Reads filtering finished", "2 of 3 samples completed."], "ticks": 900,
                "max_gap": 0.2, "start_folder": ["keep.bam was deleted from the start folder"]}
        self.assertEqual(self.h.check_window(seen), ["keep.bam was deleted from the start folder"])


if __name__ == "__main__":
    unittest.main()
