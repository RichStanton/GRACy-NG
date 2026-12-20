"""#412: stage 2 failed on NFS after SPAdes had succeeded, removing SPAdes' folders.

getBestAssembly.py left the last SPAdes run's scaffolds.fasta open. On NFS a deleted file that is still
open stays in its folder as .nfsXXXX, so removing the folder failed and the sample with it. The file is
now closed, and stage 2 removes the folders itself, best effort: one it can't remove is left, logged and
warned of, and the sample completes. Local disks don't keep open files, so the first test catches the
open file itself (Python's ResourceWarning), and the second makes a folder undeletable another way.
"""
import errno
import os
import stat
import subprocess
import sys
import unittest

TESTS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TESTS)
from test_assembly_helpers_fail_loudly import READS50, UTILS  # noqa: E402
REPO = os.path.dirname(TESTS)
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
import assemblyconf  # noqa: E402
import assemblylimits  # noqa: E402
import assemblypipeline  # noqa: E402
import intermediates  # noqa: E402
import toolrunner  # noqa: E402
from test_assembly_limits import SpadesCase  # noqa: E402
from test_assemblypipeline import BatchFolder  # noqa: E402
from test_toolrunner import FakeInstall  # noqa: E402


class ChoosingTheBestAssembly(SpadesCase):
    """The real getBestAssembly.py, with SPAdes and seqtk stood in."""

    def test_it_leaves_no_file_open(self):
        r1 = self.write("s_1.fastq", READS50)
        r2 = self.write("s_2.fastq", READS50.replace("/1", "/2"))
        proc = subprocess.run([sys.executable, "-X", "dev", os.path.join(UTILS, "getBestAssembly.py"),
                               r1, r2, "stats.txt", self.inst + "/", "2", "4"],
                              cwd=self.work, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("ResourceWarning", proc.stderr)


class Stage2(BatchFolder):
    """Stage 2 through the pipeline, the later stages left out: a stand-in getBestAssembly.py leaves three
    SPAdes folders, as the real one now does, and stage 2 removes them."""

    def setUp(self):
        super().setUp()
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        self.inst.tool("condaApp", "python", 'exec %s "$@"' % sys.executable)
        for later in ("_scaffold", "_first_consensus", "_refine_assembly", "_final_consensus"):
            self.addCleanup(setattr, assemblypipeline, later, getattr(assemblypipeline, later))
            setattr(assemblypipeline, later, lambda s: None)

    def stage2(self, locked=()):
        folder = os.path.join(self.inst.root, "src", "scripts", "assembly", "utils")
        os.makedirs(folder, exist_ok=True)
        for name in ("interleave-reads.py", "normalize-by-median.py"):
            self.inst.tool(toolrunner.TOOLS[name][0], name, "exit 0")
        with open(os.path.join(folder, "splitIntervealed.py"), "w") as fh:
            fh.write("open('newRead_1.fastq','w'); open('newRead_2.fastq','w')\n")
        with open(os.path.join(folder, "getBestAssembly.py"), "w") as fh:
            fh.write("import os, sys; sys.path.insert(0, %r); import assemblylimits\n"
                     "assemblylimits.write_spades_failures(10, [])\n"
                     "for d in ('outputSpades_5_0', 'outputSpades_15_0', 'outputSpades_25_0'):\n"
                     "    os.makedirs(d + '/locked'); open(d + '/locked/scaffolds.fasta', 'w')\n"
                     "    if d in %r: os.chmod(d + '/locked', 0o555)\n"
                     "open('scaffolds.fasta','w'); open('assemblyStatistics.txt','w')\n"
                     % (os.path.join(REPO, "src", "scripts", "utils"), locked))
        sample = os.path.join(self.batch_dir, "s")
        for d in locked:   # writable again, so the test's folder can be removed
            self.addCleanup(lambda d=d: os.path.isdir(os.path.join(sample, d, "locked")) and os.chmod(
                os.path.join(sample, d, "locked"), stat.S_IRWXU))
        configs = assemblyconf.load_all([self.conf("s", Reads_quality_filter="no")])
        [result] = assemblypipeline.assemble_batch(
            configs, self.settings(installation_directory=self.inst.dir), log=self.lines.append)
        self.assertTrue(result.ok, result.reason)
        with open(os.path.join(sample, "logFile.log")) as fh:
            return result, fh.read(), sorted(e for e in os.listdir(sample) if e.startswith("outputSpades"))

    def test_the_folders_are_removed(self):
        result, log, left = self.stage2()
        self.assertEqual(left, [])
        self.assertEqual(result.warnings, [])
        self.assertNotIn("WARNING!", log)

    def test_a_folder_that_cant_be_removed_is_left_and_the_sample_completes(self):
        result, log, left = self.stage2(locked=("outputSpades_15_0",))
        self.assertEqual(left, ["outputSpades_15_0"])   # the other two are gone
        self.assertEqual(result.warnings, ["intermediate files not all removed"])
        self.assertIn("\nWARNING! SPAdes output not all removed: outputSpades_15_0: ", log)
        self.assertIn("remove it by hand", log)

    def test_the_summary_says_it_once_when_the_end_clean_up_fails_too(self):
        self.addCleanup(setattr, intermediates, "clean_up", intermediates.clean_up)
        intermediates.clean_up = lambda folder, name: ("WARNING! Intermediate files not all removed\n",
                                                       [intermediates.NOT_ALL_REMOVED])
        result, _, _ = self.stage2(locked=("outputSpades_15_0",))
        self.assertEqual(result.warnings, ["intermediate files not all removed"])


class WhatTheLogSays(unittest.TestCase):

    def test_nfs_is_named_when_the_folder_is_not_empty(self):
        exc = OSError(errno.ENOTEMPTY, os.strerror(errno.ENOTEMPTY), "outputSpades_89928_1")
        self.assertEqual(assemblylimits.not_removed_lines([("outputSpades_89928_1", exc)]), [
            "WARNING! SPAdes output not all removed: outputSpades_89928_1: [Errno 39] Directory not empty: "
            "'outputSpades_89928_1' (on NFS, a file something still has open); remove it by hand\n"])

    def test_nfs_is_not_named_for_another_error(self):
        exc = OSError(errno.EACCES, os.strerror(errno.EACCES), "scaffolds.fasta")
        [line] = assemblylimits.not_removed_lines([("outputSpades_5_0", exc)])
        self.assertNotIn("NFS", line)
        self.assertTrue(line.endswith("Permission denied: 'scaffolds.fasta'; remove it by hand\n"))


if __name__ == "__main__":
    unittest.main()
