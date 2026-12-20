"""Java tools and the locale (#356).

bioconda's picard and varscan wrappers export LC_ALL=en_US.UTF-8. Where that locale isn't installed,
Java falls back to ASCII for file names, so a path with a non-ASCII character (`jé`) reaches the tool
as `j??` and the file isn't found. The command runner therefore starts picard's and varscan's jars
itself, with the env's Java, and gives every Java tool (picard, varscan, java: webin-cli) a UTF-8
locale that exists on the machine. With none, the tool keeps the user's locale and tools.log says so.

The first tests use a fake installation (test_toolrunner.FakeInstall) whose `java` prints its
arguments and LC_ALL. RealTools runs the real picard and varscan under LANG=C in a folder named `jé`.
"""

import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
sys.path.insert(0, os.path.join(REPO, "tests"))

import toolrunner  # noqa: E402
from test_toolrunner import RunnerTestCase  # noqa: E402

SHOW = 'echo "LC_ALL=${LC_ALL-unset}"; for a in "$@"; do echo "$a"; done'
# For a pipeline stage (#420): reads its input to the end, as a real tool does, so the stage before
# it isn't killed by SIGPIPE. Not SHOW itself: run() hands a tool the tests' own stdin, which a
# lone fake would wait on. The 128 KiB it writes, twice a Linux pipe buffer, make a stage that
# didn't read fail every time rather than now and then: drop the `cat` and the test fails.
SHOW_DRAINING = SHOW + "; head -c 131072 /dev/zero | tr '\\0' '\\n'; cat >/dev/null"


class JavaTestCase(RunnerTestCase):

    def setUp(self):
        super().setUp()
        self.java = self.inst.tool("condaCurrent", "java", SHOW)
        self.inst.tool("condaCurrent", "samtools", SHOW)
        share = os.path.join(self.inst.root, "src", "condaCurrent", "share")
        for jar in ("picard-3.5.0-1/picard.jar", "varscan-2.4.6-1/VarScan.jar"):
            os.makedirs(os.path.dirname(os.path.join(share, jar)), exist_ok=True)
            open(os.path.join(share, jar), "w").close()
        self.share = share
        self.locales(["C", "C.utf8", "POSIX"])
        self.environ = mock.patch.dict(os.environ, {"LC_ALL": "C"})
        self.environ.start()
        self.addCleanup(self.environ.stop)

    def locales(self, names):
        """What `locale -a` lists on the pretend machine."""
        patch = mock.patch.object(toolrunner, "_installed_locales", lambda: list(names))
        patch.start()
        self.addCleanup(patch.stop)
        toolrunner.utf8_locale.cache_clear()
        self.addCleanup(toolrunner.utf8_locale.cache_clear)

    def shown(self, tool, *args, log=None, runner=None):
        """What the fake tool was started with: (LC_ALL, [argv after the program])."""
        out = (runner or self.runner(None, log=log)).run(tool, *args).splitlines()
        return out[0].split("=", 1)[1], out[1:]


class HowJavaToolsAreStarted(JavaTestCase):

    def test_picard_runs_its_jar_with_the_envs_java(self):
        _, argv = self.shown("picard", "AddOrReplaceReadGroups", "I=in.bam")
        self.assertEqual(argv, ["-Xms512m", "-Xmx2g", "-jar", os.path.join(self.share, "picard-3.5.0-1", "picard.jar"),
                                "AddOrReplaceReadGroups", "I=in.bam"])

    def test_varscan_runs_its_jar_with_the_envs_java(self):
        _, argv = self.shown("varscan", "mpileup2cns", "pileup.txt")
        self.assertEqual(argv, ["-Xms1g", "-Xmx2g", "-jar", os.path.join(self.share, "varscan-2.4.6-1", "VarScan.jar"),
                                "mpileup2cns", "pileup.txt"])

    def test_java_options_given_go_before_the_jar_and_replace_the_memory_defaults(self):
        _, argv = self.shown("picard", "-Xmx8g", "-Dsamjdk.compression_level=1", "MarkDuplicates")
        self.assertEqual(argv, ["-Xmx8g", "-Dsamjdk.compression_level=1", "-jar",
                                os.path.join(self.share, "picard-3.5.0-1", "picard.jar"), "MarkDuplicates"])

    def test_the_jar_is_found_whatever_its_version(self):
        os.rename(os.path.join(self.share, "picard-3.5.0-1"), os.path.join(self.share, "picard-3.6.1-0"))
        _, argv = self.shown("picard", "SortVcf")
        self.assertEqual(argv[3], os.path.join(self.share, "picard-3.6.1-0", "picard.jar"))

    def test_a_missing_jar_is_not_installed(self):
        shutil.rmtree(os.path.join(self.share, "picard-3.5.0-1"))
        with self.assertRaises(toolrunner.ToolError) as ctx:
            self.runner(None).run("picard", "SortVcf")
        self.assertIn("not installed at", str(ctx.exception))
        self.assertIn("picard", str(ctx.exception))

    def test_a_users_java_home_isnt_used(self):
        other = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, other)
        os.makedirs(os.path.join(other, "bin"))
        with open(os.path.join(other, "bin", "java"), "w") as fh:
            fh.write("#!/bin/sh\necho LC_ALL=wrong java\n")
        os.chmod(os.path.join(other, "bin", "java"), 0o755)
        with mock.patch.dict(os.environ, {"JAVA_HOME": other}):
            _, argv = self.shown("picard", "SortVcf")
        self.assertEqual(argv[-1], "SortVcf")


class TheLocale(JavaTestCase):

    def test_java_tools_get_a_utf8_locale(self):
        for tool in ("picard", "varscan", "java"):
            with self.subTest(tool=tool):
                self.assertEqual(self.shown(tool, "x")[0], "C.utf8")

    def test_other_tools_keep_the_users_locale(self):
        self.assertEqual(self.shown("samtools", "x")[0], "C")

    def test_in_a_pipeline_only_the_java_stage_gets_it(self):
        for tool in ("java", "samtools"):   # stdin=os.devnull below: the first stage reads nothing
            self.inst.tool("condaCurrent", tool, SHOW_DRAINING)
        out = self.runner(None).run_pipeline(["samtools", "x"], ["java", "y"], stdin=os.devnull)
        self.assertEqual(out.splitlines()[0], "LC_ALL=C.utf8")   # java's output, last stage
        out = self.runner(None).run_pipeline(["java", "y"], ["samtools", "x"], stdin=os.devnull)
        self.assertEqual(out.splitlines()[0], "LC_ALL=C")

    def test_c_utf8_comes_first_then_en_us_then_any(self):
        for names, chosen in ((["en_US.utf8", "C.UTF-8", "de_DE.utf8"], "C.UTF-8"),
                              (["de_DE.utf8", "en_US.UTF-8", "POSIX"], "en_US.UTF-8"),
                              (["C", "POSIX", "fr_FR.utf8", "de_DE.UTF-8"], "fr_FR.utf8"),
                              (["C", "POSIX", "en_US", "en_US.iso88591"], None)):
            with self.subTest(names=names):
                self.assertEqual(toolrunner.choose_utf8_locale(names), chosen)

    def test_it_is_found_once(self):
        calls = []
        with mock.patch.object(toolrunner, "_installed_locales", lambda: calls.append(1) or ["C.utf8"]):
            toolrunner.utf8_locale.cache_clear()
            for _ in range(3):
                self.shown("picard", "x")
        self.assertEqual(calls, [1])

    def test_with_no_utf8_locale_java_keeps_the_users_and_tools_log_says_so_once(self):
        self.locales(["C", "POSIX"])
        detail = os.path.join(self.work, "tools.log")
        runner = self.runner(None, log=toolrunner.SampleLog(io.StringIO(), detail))   # one sample's
        self.assertEqual(self.shown("picard", "x", runner=runner)[0], "C")
        self.shown("varscan", "x", runner=runner)
        self.shown("samtools", "x", runner=runner)
        with open(detail) as fh:
            text = fh.read()
        self.assertEqual(text.count(toolrunner.NO_UTF8_LOCALE), 1)
        self.assertEqual(toolrunner.NO_UTF8_LOCALE,
                         "no UTF-8 locale on this machine: Java tools can't read non-ASCII paths")

    def test_no_utf8_locale_and_no_java_tool_says_nothing(self):
        self.locales(["C"])
        detail = os.path.join(self.work, "tools.log")
        self.shown("samtools", "x", log=toolrunner.SampleLog(io.StringIO(), detail))
        with open(detail) as fh:
            self.assertNotIn("UTF-8", fh.read())


RUNNER = toolrunner.ToolRunner(REPO + "/")


@unittest.skipUnless(os.path.isfile(RUNNER.argv("samtools")[0]), "needs the installed toolchain")
@unittest.skipUnless(toolrunner.utf8_locale(), "this machine has no UTF-8 locale")
class RealTools(unittest.TestCase):
    """The real picard and varscan, under LANG=C, in a folder named jé (#356)."""

    def setUp(self):
        self.dir = os.path.join(tempfile.mkdtemp(), "jé")
        self.addCleanup(shutil.rmtree, os.path.dirname(self.dir))
        os.mkdir(self.dir)
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        os.chdir(self.dir)
        patch = mock.patch.dict(os.environ, {"LANG": "C", "LC_ALL": "C"})
        patch.start()
        self.addCleanup(patch.stop)

    def test_picard_reads_and_writes_there(self):
        with open("in.sam", "w") as fh:
            fh.write("@SQ\tSN:r\tLN:33\nq1\t0\tr\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n")
        RUNNER.run("samtools", "view", "-b", "-o", "in.bam", "in.sam")
        RUNNER.run("picard", "AddOrReplaceReadGroups", "I=" + os.path.join(self.dir, "in.bam"), "O=rg.bam",
                   "SO=coordinate", "RGID=id", "RGLB=library", "RGPL=Ilumina", "RGPU=machine", "RGSM=Consensus")
        self.assertIn("RG\tID:id", RUNNER.run("samtools", "view", "-H", "rg.bam"))

    def test_varscan_reads_there(self):
        with open("pileup.txt", "w") as fh:
            fh.write("r\t5\tA\t3\tCCC\tIII\n")
        out = os.path.join(self.dir, "out.vcf")
        RUNNER.run("varscan", "mpileup2cns", os.path.join(self.dir, "pileup.txt"), "--output-vcf", "1",
                   "--min-coverage", "1", stdout=out, stdin=os.devnull)
        with open(out) as fh:
            self.assertEqual([line.split("\t")[:2] for line in fh if not line.startswith("#")], [["r", "5"]])


if __name__ == "__main__":
    unittest.main()
