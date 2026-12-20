"""The one-command pipeline's command line (src/scripts/run_pipeline.py), #234: its arguments become
fullpipeline.RunSettings; the inputs' problems are printed and nothing runs; the exit code is the
run's."""

import contextlib
import io
import os
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts"))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import fullpipeline as fp  # noqa: E402
import run_pipeline  # noqa: E402


class Main(unittest.TestCase):

    def main(self, *argv, result=None):
        self.runs = []

        def run_all(settings, log, **options):
            self.runs.append(settings)
            self.options = options
            return result or fp.RunResult([], [], 0)
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = run_pipeline.main(list(argv), run_all=run_all)
            except SystemExit as exc:
                code = exc.code
        self.out, self.err = out.getvalue(), err.getvalue()
        return code

    def test_each_message_is_a_line_as_the_windows_show_it(self):
        # #399: messages were printed with end="", but most modules write a line per call without "\n", so they
        # ran together. Each call is a line, as the windows print and append it; a "\n" in it is spacing.
        def run_all(settings, log, **options):
            for text in ("*  Analyzing first portion....", "*  *  Aligning reads", "\nPerforming scaffolding",
                         "Found UL32\n"):
                log(text)
            return fp.RunResult([], [], 0)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            run_pipeline.main(["--reads", "raw", "--out", "results", "--no-host-removal"], run_all=run_all)
        self.assertEqual(out.getvalue(),
                         "*  Analyzing first portion....\n*  *  Aligning reads\n\nPerforming scaffolding\nFound UL32\n\n")

    def test_the_arguments_become_the_runs_settings(self):
        code = self.main("--reads", "raw", "--out", "results", "--host-index", "/ref/GRCh38", "--threads", "16",
                         "--memory-gb", "32", "--adapter1", "ACGT", "--adapter2", "TTGA",
                         "--assembly-template", "lab.conf", "--genotyping-db", "db.txt")
        self.assertEqual(code, 0)
        self.assertEqual(self.runs, [fp.RunSettings(
            reads_dir="raw", out_dir="results", host_index="/ref/GRCh38", installation_directory=REPO + "/",
            threads=16, memory_gb=32, adapter1="ACGT", adapter2="TTGA", assembly_template="lab.conf",
            genotyping_db="db.txt")])

    def test_the_defaults(self):
        self.main("--reads", "raw", "--out", "results", "--no-host-removal")
        self.assertEqual(self.runs, [fp.RunSettings(reads_dir="raw", out_dir="results", host_index=None,
                                                    installation_directory=REPO + "/")])

    def test_poly_g_trimming(self):
        # #417: auto (the default) lets reads filtering decide per sample; on and off force it.
        self.main("--reads", "raw", "--out", "results", "--no-host-removal")
        self.assertEqual(self.runs[0].poly_g, "auto")
        for value in ("auto", "on", "off"):
            with self.subTest(value=value):
                self.main("--reads", "raw", "--out", "results", "--no-host-removal", "--poly-g", value)
                self.assertEqual(self.runs[0].poly_g, value)
        self.assertEqual(self.main("--reads", "raw", "--out", "results", "--no-host-removal", "--poly-g", "yes"), 2)
        self.assertEqual(self.runs, [])

    def test_host_removal_must_be_chosen(self):
        self.assertEqual(self.main("--reads", "raw", "--out", "results"), 2)
        self.assertIn("one of the arguments --host-index --no-host-removal is required", self.err)
        self.assertEqual(self.runs, [])

    def test_not_both(self):
        self.assertEqual(self.main("--reads", "raw", "--out", "results", "--host-index", "x", "--no-host-removal"), 2)
        self.assertEqual(self.runs, [])

    def test_the_inputs_problems_are_printed_and_the_exit_code_is_1(self):
        code = self.main("--reads", "raw", "--out", "results", "--no-host-removal",
                         result=fp.RunResult(["raw: no such folder", "db: no such genotyping database"], [], 1))
        self.assertEqual(code, 1)
        self.assertEqual(self.err, "Nothing was run:\n  raw: no such folder\n  db: no such genotyping database\n")

    def test_a_run_with_a_failure_exits_1(self):
        code = self.main("--reads", "raw", "--out", "results", "--no-host-removal",
                         result=fp.RunResult([], [("a", fp.FILTERING, "FAILED (x)")], 1))
        self.assertEqual(code, 1)

    def test_resuming(self):
        command = ("--reads", "raw", "--out", "results", "--no-host-removal")
        self.main(*command)
        self.assertEqual(self.options, dict(resume=False, allow_version_change=False))
        self.main(*command, "--resume")
        self.assertEqual(self.options, dict(resume=True, allow_version_change=False))
        self.main(*command, "--resume", "--allow-version-change")
        self.assertEqual(self.options, dict(resume=True, allow_version_change=True))

    def test_allowing_a_version_change_is_for_a_resume(self):
        code = self.main("--reads", "raw", "--out", "results", "--no-host-removal", "--allow-version-change")
        self.assertEqual(code, 2)
        self.assertIn("--allow-version-change only applies with --resume", self.err)
        self.assertEqual(self.runs, [])

    def test_threads_and_memory_must_be_whole_numbers_of_at_least_1(self):
        for flag in ("--threads", "--memory-gb"):
            self.assertEqual(self.main("--reads", "r", "--out", "o", "--no-host-removal", flag, "0"), 2, flag)
            self.assertIn("must be at least 1", self.err)

    def test_less_than_4_gb_is_refused_saying_why(self):
        # #298: SPAdes' buffers don't fit in less
        self.assertEqual(self.main("--reads", "r", "--out", "o", "--no-host-removal", "--memory-gb", "3"), 2)
        self.assertIn("must be at least 4, not 3: assembly can't run reliably in less", self.err)
        self.assertEqual(self.main("--reads", "r", "--out", "o", "--no-host-removal", "--memory-gb", "4"), 0)


if __name__ == "__main__":
    unittest.main()
