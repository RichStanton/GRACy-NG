"""Tests for the #12 command runner (src/scripts/utils/toolrunner.py), design in ADR-0004.

Why this exists
---------------
GRACy ran every tool through `os.system`, which discards the exit code, so a failed step
continued silently and could produce plausible but wrong output (#33 varscan, PR #31 khmer).
The runner raises `ToolError` instead.

These tests run real processes, with no mocks: each builds a throwaway "installation directory"
whose `src/conda*/bin/` holds small executable shell scripts, so they run in CI without the
bioinformatics toolchain.
"""

import os
import shutil
import stat
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import toolrunner  # noqa: E402


class FakeInstall:
    """A temporary installation directory with executable scripts in its conda bins."""

    def __init__(self):
        self.root = tempfile.mkdtemp(prefix="toolrunner_")
        self.dir = self.root + "/"   # GRACy passes installationDirectory with a trailing slash

    def tool(self, env, name, script):
        bindir = os.path.join(self.root, "src", env, "bin")
        os.makedirs(bindir, exist_ok=True)
        path = os.path.join(bindir, name)
        with open(path, "w") as fh:
            fh.write("#!/bin/sh\n" + script + "\n")
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        return path

    def cleanup(self):
        shutil.rmtree(self.root)


class RunnerTestCase(unittest.TestCase):
    def setUp(self):
        self.inst = FakeInstall()
        self.work = tempfile.mkdtemp(prefix="toolrunner_work_")

    def tearDown(self):
        self.inst.cleanup()
        shutil.rmtree(self.work)

    def runner(self, tools, log=None):
        return toolrunner.ToolRunner(self.inst.dir, tools=tools, log=log)


class TestRunRaisesOnFailure(RunnerTestCase):

    def test_nonzero_exit_raises_with_exit_code_and_stderr_tail(self):
        self.inst.tool("conda", "failer",
                       'for i in $(seq 1 40); do echo "noise line $i" >&2; done\n'
                       'echo "fatal: index is corrupt" >&2\nexit 3')
        r = self.runner({"failer": ("conda", "failer")})
        with self.assertRaises(toolrunner.ToolError) as ctx:
            r.run("failer", "--input", "x.bam")
        err = ctx.exception
        self.assertEqual(err.tool, "failer")
        self.assertEqual(err.returncode, 3)
        self.assertEqual(err.command[-2:], ["--input", "x.bam"])
        self.assertIn("fatal: index is corrupt", err.stderr_tail)
        self.assertNotIn("noise line 1\n", err.stderr_tail, "tail should be the end, not all of stderr")
        self.assertIn("exit 3", str(err))
        self.assertIn("failer", str(err))


    def test_helper_script_failures_are_named_by_script(self):
        # "python3 exited 1" says nothing; name the helper script instead.
        self.inst.tool("conda", "python", "exit 1")
        r = self.runner({"python3": ("conda", "python")})
        with self.assertRaises(toolrunner.ToolError) as ctx:
            r.run("python3", "/g/src/scripts/assembly/utils/mergeQualFilteredMates.py", "a.fq", "b.fq")
        self.assertEqual(ctx.exception.tool, "python3 mergeQualFilteredMates.py")


class TestRedirection(RunnerTestCase):

    def test_stdout_goes_to_the_named_file(self):
        self.inst.tool("conda", "emit", 'echo "record-1"; echo "record-2"')
        out = os.path.join(self.work, "out.txt")
        self.runner({"emit": ("conda", "emit")}).run("emit", stdout=out)
        with open(out) as fh:
            self.assertEqual(fh.read(), "record-1\nrecord-2\n")

    def test_stdin_is_read_from_the_named_file(self):
        self.inst.tool("conda", "upper", "tr a-z A-Z")
        src = os.path.join(self.work, "in.txt")
        out = os.path.join(self.work, "out.txt")
        with open(src, "w") as fh:
            fh.write("acgt\n")
        self.runner({"upper": ("conda", "upper")}).run("upper", stdin=src, stdout=out)
        with open(out) as fh:
            self.assertEqual(fh.read(), "ACGT\n")


class TestToolResolution(RunnerTestCase):

    def test_unknown_tool_fails_before_running_anything(self):
        marker = os.path.join(self.work, "ran")
        self.inst.tool("conda", "real", "touch " + marker)
        with self.assertRaises(toolrunner.UnknownToolError):
            self.runner({"real": ("conda", "real")}).run("not-a-tool")
        self.assertFalse(os.path.exists(marker))

    def test_missing_binary_raises_tool_error_naming_the_path(self):
        r = self.runner({"ghost": ("conda", "ghost")})
        with self.assertRaises(toolrunner.ToolError) as ctx:
            r.run("ghost")
        self.assertIn("not installed at", str(ctx.exception))
        self.assertIn(os.path.join("src", "conda", "bin", "ghost"), str(ctx.exception))

    def test_default_table_maps_tools_to_their_env(self):
        r = toolrunner.ToolRunner("/opt/gracy/")
        # #193 / ADR-0008: the tools in condaTools (today's versions), GRACy's own Python in condaApp,
        # an upgraded tool in condaCurrent (samtools 1.25, #194).
        self.assertEqual(r.argv("bedtools"), ["/opt/gracy/src/condaTools/bin/bedtools"])   # held (#199)
        for tool in ("exonerate", "cd-hit-est", "cap3", "lastz", "blastn", "tblastn", "makeblastdb",   # #199
                     "perl", "curl", "prinseq-lite.pl", "fastuniq", "fastq_to_fasta",   # #200
                     "interleave-reads.py", "normalize-by-median.py", "trim_galore", "seqtk", "jellyfish"):
            self.assertEqual(r.argv(tool), ["/opt/gracy/src/condaCurrent/bin/" + tool])
        self.assertEqual(r.argv("samtools"), ["/opt/gracy/src/condaCurrent/bin/samtools"])
        self.assertEqual(r.argv("bwa"), ["/opt/gracy/src/condaCurrent/bin/bwa"])   # #195
        self.assertEqual(r.argv("python3"), ["/opt/gracy/src/condaApp/bin/python"])
        # bowtie2-build is a Python wrapper (`#!/usr/bin/env python3`): run by its env's Python, with
        # bowtie2 in the current env (#195).
        self.assertEqual(r.argv("bowtie2"), ["/opt/gracy/src/condaCurrent/bin/bowtie2"])
        self.assertEqual(r.argv("bowtie2-build"), ["/opt/gracy/src/condaCurrent/bin/python",
                                                   "/opt/gracy/src/condaCurrent/bin/bowtie2-build"])
        self.assertEqual(r.argv("bcftools"), ["/opt/gracy/src/condaCurrent/bin/bcftools"])   # #197
        for tool in ("ragout", "nucmer", "show-coords"):     # the ex-conda2 tools frozen at their last release (#17)
            self.assertEqual(r.argv(tool), ["/opt/gracy/src/condaLegacy/bin/" + tool])
        self.assertEqual(r.argv("lofreq"), ["/opt/gracy/src/condaLofreq/bin/lofreq"])   # 2.1.5, own env (#198)
        self.assertEqual(r.argv("spades.py"), ["/opt/gracy/src/condaSpades/bin/python",
                                               "/opt/gracy/src/condaSpades/bin/spades.py"])

    def test_bam2fastq_is_gone(self):
        # #200: samtools writes a BAM's pairs (bamfastq.bam_to_fastq); bam2fastq was on its author's
        # channel only.
        with self.assertRaises(toolrunner.UnknownToolError):
            toolrunner.ToolRunner("/opt/gracy/").argv("bam2fastq")

    def test_python2_is_gone(self):
        # #17 / ADR-0005: no Python 2 anywhere; scaffold_builder.py runs on python3.
        with self.assertRaises(toolrunner.UnknownToolError):
            toolrunner.ToolRunner("/opt/gracy/").argv("python2")
        envs = {spec[0] for spec in toolrunner.TOOLS.values()}
        self.assertNotIn("conda2", envs)

    def test_default_table_covers_every_bundled_tool_the_pipeline_calls(self):
        # Every `src/<env>/bin/<tool>` that live code calls must be in the table, in the same env,
        # so migrating a call can never silently switch environment.
        import re
        pattern = re.compile(r'src/(conda\w*)/bin/([A-Za-z0-9_.+-]+)')
        used = set()
        for dirpath, _, files in os.walk(os.path.join(REPO, "src", "scripts")):
            for f in files:
                if not f.endswith(".py"):
                    continue
                with open(os.path.join(dirpath, f), errors="ignore") as fh:
                    for line in fh:
                        if line.lstrip().startswith("#"):
                            continue
                        used.update(pattern.findall(line))
        r = toolrunner.ToolRunner("/x/")
        for env, binary in sorted(used):
            if binary == "python":
                continue   # the interpreter is named python3 (checked above)
            if env == "condaSpades" and binary == "spades.py":
                continue   # checked above
            self.assertNotEqual(env, "conda", "src/conda/bin/%s: the old Miniconda env is gone (#193)" % binary)
            with self.subTest(tool=binary):
                self.assertEqual(r.argv(binary), ["/x/src/%s/bin/%s" % (env, binary)])


class TestPipeline(RunnerTestCase):

    def test_pipeline_output_flows_through_every_stage(self):
        self.inst.tool("conda", "emit", 'printf "b\\na\\nc\\n"')
        self.inst.tool("conda", "sorter", "sort")
        out = os.path.join(self.work, "sorted.txt")
        tools = {"emit": ("conda", "emit"), "sorter": ("conda", "sorter")}
        self.runner(tools).run_pipeline(["emit"], ["sorter"], stdout=out)
        with open(out) as fh:
            self.assertEqual(fh.read(), "a\nb\nc\n")

    def test_failure_in_the_first_stage_raises_even_if_the_last_succeeds(self):
        # A shell pipe reports only the last stage, so `samtools depth ... | awk ...` with a
        # failing samtools looked like success.
        self.inst.tool("conda", "badsource", 'echo "partial"; echo "samtools: truncated file" >&2; exit 1')
        self.inst.tool("conda", "counter", "wc -l")
        tools = {"badsource": ("conda", "badsource"), "counter": ("conda", "counter")}
        with self.assertRaises(toolrunner.ToolError) as ctx:
            self.runner(tools).run_pipeline(["badsource"], ["counter"],
                                            stdout=os.path.join(self.work, "n.txt"))
        self.assertEqual(ctx.exception.tool, "badsource")
        self.assertEqual(ctx.exception.returncode, 1)
        self.assertIn("truncated file", ctx.exception.stderr_tail)


class TestLogging(RunnerTestCase):

    def _log(self):
        summary = open(os.path.join(self.work, "logFile.log"), "w")
        self.addCleanup(summary.close)
        return summary, toolrunner.SampleLog(summary, os.path.join(self.work, "tools.log"))

    def _read(self, name):
        with open(os.path.join(self.work, name)) as fh:
            return fh.read()

    def test_success_is_one_summary_line_and_full_detail(self):
        self.inst.tool("conda", "chatty", 'echo "to stdout"; echo "to stderr" >&2')
        summary, log = self._log()
        self.runner({"chatty": ("conda", "chatty")}, log=log).run("chatty", "--flag")
        summary.flush()
        lines = [l for l in self._read("logFile.log").splitlines() if l.strip()]
        self.assertEqual(len(lines), 1, lines)
        self.assertRegex(lines[0], r"^\d\d:\d\d:\d\d OK chatty \(\d+\.\d s\)$")
        detail = self._read("tools.log")
        self.assertIn("chatty --flag", detail)
        self.assertIn("to stdout", detail)
        self.assertIn("to stderr", detail)

    def test_failure_is_logged_with_the_error_block_before_raising(self):
        self.inst.tool("conda", "failer", 'echo "bad input" >&2; exit 2')
        summary, log = self._log()
        with self.assertRaises(toolrunner.ToolError):
            self.runner({"failer": ("conda", "failer")}, log=log).run("failer", "x")
        summary.flush()
        text = self._read("logFile.log")
        self.assertRegex(text, r"\d\d:\d\d:\d\d FAILED failer exit 2")
        self.assertIn("bad input", text)
        self.assertIn("failer x", self._read("tools.log"))

    def test_without_a_log_tool_output_goes_to_our_stderr(self):
        # Helper scripts run as subprocesses of an outer run(), which captures their stderr
        # into tools.log, so a helper's own tools' output must not be swallowed.
        self.inst.tool("conda", "chatty", 'echo "inner tool says hi" >&2')
        code = ("import sys; sys.path.insert(0, %r); import toolrunner; "
                "toolrunner.ToolRunner(%r, tools={'chatty': ('conda', 'chatty')}).run('chatty')"
                % (os.path.join(REPO, "src", "scripts", "utils"), self.inst.dir))
        import subprocess
        proc = subprocess.run([sys.executable, "-c", code], stderr=subprocess.PIPE,
                              universal_newlines=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("inner tool says hi", proc.stderr)


class TestToolEnvironment(RunnerTestCase):

    def test_tools_can_call_other_bundled_tools_by_bare_name(self):
        # #33: the bundled varscan wrapper runs plain `java`; it must resolve to our conda bin
        # even when the parent's PATH doesn't include it.
        self.inst.tool("condaCurrent", "fakejava", 'echo "java ran"')   # java is current's (#196), on PATH
        self.inst.tool("condaTools", "wrapper", "fakejava")
        saved = os.environ["PATH"]
        os.environ["PATH"] = "/usr/bin:/bin"
        try:
            out = self.runner({"wrapper": ("condaTools", "wrapper")}).run("wrapper")
        finally:
            os.environ["PATH"] = saved
        self.assertEqual(out, "java ran\n")


class TestRemoveFiles(unittest.TestCase):
    """`rm -f a *.txt` replacement for migrated code (ADR-0004 decision 9)."""

    def test_removes_names_and_globs_and_ignores_missing(self):
        work = tempfile.mkdtemp(prefix="rmf_")
        self.addCleanup(shutil.rmtree, work)
        for name in ("a.fastq", "x_filterStats.txt", "y_filterStats.txt", "keep.fq"):
            open(os.path.join(work, name), "w").close()
        prev = os.getcwd()
        os.chdir(work)
        try:
            toolrunner.remove_files("a.fastq", "*filterStats.txt", "not-there.fq", "null")
        finally:
            os.chdir(prev)
        self.assertEqual(sorted(os.listdir(work)), ["keep.fq"])


class TestRemoveAll(unittest.TestCase):
    """`rm -rf PATTERN ...` replacement: files and folders, missing ones ignored (#42)."""

    def test_removes_files_and_folders_matching_and_ignores_missing(self):
        work = tempfile.mkdtemp(prefix="rmrf_")
        self.addCleanup(shutil.rmtree, work)
        os.makedirs(os.path.join(work, "standard_output", "sub"))
        for name in ("a.bam", "b.bam", "keep.fasta", os.path.join("standard_output", "sub", "x")):
            open(os.path.join(work, name), "w").close()
        prev = os.getcwd()
        os.chdir(work)
        try:
            toolrunner.remove_all("*.bam", "standard*", "nothing*", "missing.txt")
        finally:
            os.chdir(prev)
        self.assertEqual(sorted(os.listdir(work)), ["keep.fasta"])


class TestBestEffort(RunnerTestCase):
    """Steps whose failure the pipeline already handles (e.g. per-range scaffold joining, #44)."""

    def test_failure_is_logged_and_reported_not_raised(self):
        self.inst.tool("conda", "joiner", 'echo "IndexError: list index out of range" >&2; exit 1')
        note = os.path.join(self.work, "log.txt")
        with open(note, "w") as fh:
            ok = self.runner({"joiner": ("conda", "joiner")}).run_best_effort(
                fh, "joining range 4000-4500", "joiner", "join", "a.fa")
        self.assertFalse(ok)
        with open(note) as fh:
            text = fh.read()
        self.assertIn("joining range 4000-4500 failed", text)
        self.assertIn("joiner exited 1", text)

    def test_success_returns_true(self):
        self.inst.tool("conda", "joiner", "exit 0")
        with open(os.path.join(self.work, "log.txt"), "w") as fh:
            self.assertTrue(self.runner({"joiner": ("conda", "joiner")}).run_best_effort(
                fh, "joining", "joiner"))

    def test_unknown_tool_still_raises(self):
        # a programming error is never "best effort"
        with open(os.path.join(self.work, "log.txt"), "w") as fh:
            with self.assertRaises(toolrunner.UnknownToolError):
                self.runner({}).run_best_effort(fh, "joining", "nope")


class TestConcatFiles(unittest.TestCase):
    """`cat a b > c` replacement (#44): like cat, a missing input is reported and skipped."""

    def test_concatenates_in_order_and_skips_missing_inputs(self):
        work = tempfile.mkdtemp(prefix="cat_")
        self.addCleanup(shutil.rmtree, work)
        a, b, out = (os.path.join(work, n) for n in ("a.fa", "b.fa", "out.fa"))
        with open(a, "w") as fh:
            fh.write(">a\nAC\n")
        with open(b, "w") as fh:
            fh.write(">b\nGT\n")
        toolrunner.concat_files(out, a, os.path.join(work, "missing.fa"), b)
        with open(out) as fh:
            self.assertEqual(fh.read(), ">a\nAC\n>b\nGT\n")


if __name__ == "__main__":
    unittest.main()
