"""The missing-end smoke test (#116): `smoke_assembly.sh --missing-end`, and the check that no other
assembly smoke run reports a missing end.

`--missing-end` is the coverage-gap run (#58) with one more window removed from the assembly reads
only: window C, Merlin 1,501-2,500, near the 5' end. No assembled sequence reaches past it, so the
genome started later than Merlin's (glossary: *missing end*), and stage 6 reported a 5' missing end
of about 2.5 kb. Since #122 stage 6 retries the end with the fill reads, which cover window C, so the
run expects the 5' end rebuilt from them and no missing end. These tests cover what doesn't
need the toolchain: the generator's extra list, the committed list, the conf, the mode's
exclusivity, and the checks on synthetic run folders.
"""
import contextlib
import importlib.util
import io
import shutil
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "tests" / "harness"
FIXTURES = REPO / "tests" / "fixtures" / "coverage_gap"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, str(HARNESS / (name + ".py")))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gen = _load("make_coverage_gap_fixture")
h = _load("smoke_assembly")

HEADER = "WARNING! Genome ends unlike the reference (Merlin):\n"


class Fixture(unittest.TestCase):

    def test_window_c_is_removed_from_the_assembly_reads_only_in_its_own_list(self):
        self.assertEqual(gen.WINDOW_C, (1501, 2500))
        self.assertEqual(gen.REMOVALS["merlin_missing_end"], ("merlin", (gen.WINDOW_C,)))
        # the coverage-gap lists, and so its golden, are unchanged
        self.assertEqual(gen.REMOVALS["merlin"][1], (gen.WINDOW_A, gen.WINDOW_B))
        self.assertEqual(gen.REMOVALS["merlinVar"][1], (gen.WINDOW_B,))

    def test_committed_list_is_sorted_unique_and_plausibly_sized(self):
        names = (FIXTURES / "merlin_missing_end_remove.txt").read_text().splitlines()
        self.assertEqual(names, sorted(set(names)))
        self.assertTrue(400 <= len(names) <= 900, len(names))
        self.assertTrue(all(n.startswith("merlinGenome-") and "/" not in n for n in names))


class Conf(unittest.TestCase):

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(prefix="missing_end_conf_"))
        self.addCleanup(shutil.rmtree, str(self.dir))

    def test_the_assembly_reads_also_lose_window_c_and_the_fill_reads_dont(self):
        reads = self.dir / "reads"
        reads.mkdir()
        for stem in ("merlin", "merlinVar"):
            for mate in ("1", "2"):
                (reads / ("%s_%s.fastq" % (stem, mate))).write_text(
                    "".join("@%s/%s\nACGT\n+\nIIII\n" % (n, mate) for n in ("keep", "gapA", "endC")))
        lists = self.dir / "lists"
        lists.mkdir()
        (lists / "merlin_remove.txt").write_text("gapA\n")
        (lists / "merlinVar_remove.txt").write_text("gapA\n")
        (lists / "merlin_missing_end_remove.txt").write_text("endC\n")
        h.render_gap_conf(self.dir, reads_dir=reads, lists_dir=lists, report=lambda line: None,
                          missing_end=True)
        gap_reads = self.dir / h.GAP_READS_FOLDER
        self.assertEqual((gap_reads / "merlin_1.fastq").read_text(), "@keep/1\nACGT\n+\nIIII\n")
        self.assertEqual((gap_reads / "merlinVar_1.fastq").read_text(),
                         "@keep/1\nACGT\n+\nIIII\n@endC/1\nACGT\n+\nIIII\n")

    def test_mode_is_exclusive(self):
        for other in ("--coverage-gap", "--variant-reads", "--with-failing-genome"):
            with self.subTest(other=other), self.assertRaises(SystemExit) as cm:
                with contextlib.redirect_stderr(io.StringIO()):
                    h.main(["--missing-end", other])
            self.assertEqual(cm.exception.code, 2)


class Checks(unittest.TestCase):

    def setUp(self):
        self.run_dir = Path(tempfile.mkdtemp(prefix="missing_end_run_"))
        self.addCleanup(shutil.rmtree, str(self.run_dir))
        (self.run_dir / h.PROJECT_NAME).mkdir()

    def log(self, text):
        (self.run_dir / h.PROJECT_NAME / "logFile.log").write_text("Second consensus calling started\n" + text)

    REBUILT = "5' end rebuilt from the fill reads (the assembly reads didn't reach it)\n"

    def test_the_end_rebuilt_from_the_fill_reads_passes(self):
        self.log(self.REBUILT)
        problems, notes = h.check_missing_end(self.run_dir)
        self.assertEqual(problems, [])
        self.assertEqual(notes, ["logFile.log: " + self.REBUILT.strip()])

    def test_the_116_report_now_fails(self):
        # Before #122 this was the expected result: the end missing, about 2.5 kb.
        self.log(HEADER + "5' end: missing end, about 2,500 bp (genome starts at Merlin ~2,510)\n")
        problems = "\n".join(h.check_missing_end(self.run_dir)[0])
        self.assertIn("no line '5' end rebuilt from the fill reads", problems)
        self.assertIn("reports 5' end: missing end, about 2,500 bp", problems)

    def test_a_3_prime_end_from_the_fill_reads_or_failed_marker_fails(self):
        self.log(self.REBUILT + self.REBUILT.replace("5'", "3'"))
        (self.run_dir / h.PROJECT_NAME / "FAILED").write_text("stage: 6\n")
        problems = " ".join(h.check_missing_end(self.run_dir)[0])
        self.assertIn("3' end rebuilt from the fill reads", problems)
        self.assertIn("FAILED", problems)

    def test_other_runs_must_not_report_a_missing_end(self):
        self.log("WARNING! 1 gap left open. Positions in merlin_genome.fasta:\n119985-121019 (x)\n")
        self.assertEqual(h.check_no_missing_end(self.run_dir), [])
        self.log(HEADER + "3' end: missing end, about 1,500 bp (genome ends at Merlin ~234,150)\n")
        problems = h.check_no_missing_end(self.run_dir)
        self.assertTrue(any("3' end: missing end" in p for p in problems), problems)


class Golden(unittest.TestCase):

    def test_missing_end_golden_is_committed_and_pins_the_rebuilt_genome(self):
        # #116 blessed a genome ~2.5 kb short (233,137 bp); since #122 the 5' end is rebuilt from the
        # fill reads, so it is as long as the coverage-gap run's (235,645 bp), and B's 1,020 N stay
        text = (REPO / "tests" / "expected" / "smoke_assembly_missing_end.fingerprint").read_text()
        self.assertIn("sha256=", text)
        self.assertIn("length=235645 bp  N=1020 ", text)


if __name__ == "__main__":
    unittest.main()
