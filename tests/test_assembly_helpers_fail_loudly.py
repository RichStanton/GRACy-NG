"""#12: assembly stage 1-2 helper scripts must fail when a tool they run fails.

Why this exists
---------------
Many pipeline steps run a helper script (`python3 helper.py ...`), and the helper runs the real
tool. With `os.system` inside the helper, a failing tool still left the helper exiting 0, so the
outer runner saw success. Now the helpers use the command runner, so a failing inner tool makes
the helper exit non-zero (ADR-0004 decision 7).

Each test runs the real helper script as a subprocess against a throwaway installation directory
whose tools are small shell scripts, so no bioinformatics toolchain is needed.
"""

import os
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UTILS = os.path.join(REPO, "src", "scripts", "assembly", "utils")
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
import toolrunner  # noqa: E402



class HelperTestCase(unittest.TestCase):
    def setUp(self):
        self.inst = tempfile.mkdtemp(prefix="helper_inst_")
        self.work = tempfile.mkdtemp(prefix="helper_work_")
        self.addCleanup(shutil.rmtree, self.inst)
        self.addCleanup(shutil.rmtree, self.work)
        # Helpers that call `python3 <other helper>` need a real interpreter in the fake install,
        # and that interpreter must find the real helper scripts, so link src/scripts too.
        os.makedirs(os.path.join(self.inst, "src"))
        os.symlink(os.path.join(REPO, "src", "scripts"), os.path.join(self.inst, "src", "scripts"))
        os.symlink(os.path.join(REPO, "data"), os.path.join(self.inst, "data"))
        self.tool("condaApp", "python", 'exec %s "$@"' % sys.executable)

    def tool(self, env, name, script):
        bindir = os.path.join(self.inst, "src", env, "bin")
        os.makedirs(bindir, exist_ok=True)
        path = os.path.join(bindir, name)
        with open(path, "w") as fh:
            fh.write("#!/bin/sh\n" + script + "\n")
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)

    def helper(self, script, *args):
        return subprocess.run([sys.executable, os.path.join(UTILS, script)] + list(args),
                              cwd=self.work, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True)

    def write(self, name, text):
        path = os.path.join(self.work, name)
        with open(path, "w") as fh:
            fh.write(text)
        return path


READS50 = "".join("@r%d/1\nACGTACGTAC\n+\nIIIIIIIIII\n" % i for i in range(50))

# Fake SPAdes: `python spades.py -1 a -2 b ... -o OUTDIR`. Succeeds (writes scaffolds.fasta) only
# when the subsample size, the digits in OUTDIR "outputSpades_<n>_<b>", is in $OK_SIZES.
FAKE_SPADES = r'''
out=""; prev=""
for a in "$@"; do [ "$prev" = "-o" ] && out="$a"; prev="$a"; done
size=$(echo "$out" | sed -E 's/.*outputSpades_([0-9]+)_.*/\1/')
case " $OK_SIZES " in
  *" $size "*) mkdir -p "$out"; printf ">NODE_1\nACGTNNACGT\n>NODE_2\nACG\n" > "$out/scaffolds.fasta";;
  *) echo "SPAdes: assembly failed for $out" >&2; exit 1;;
esac
'''


class TestGetBestAssembly(HelperTestCase):

    def setUp(self):
        super().setUp()
        self.tool(toolrunner.TOOLS["seqtk"][0], "seqtk", 'cat "$3"')            # seqtk sample -sSEED FILE N
        self.tool("condaSpades", "python", FAKE_SPADES)
        self.tool("condaSpades", "spades.py", "")
        self.r1 = self.write("s_1.fastq", READS50)
        self.r2 = self.write("s_2.fastq", READS50.replace("/1", "/2"))

    def best(self, ok_sizes):
        os.environ["OK_SIZES"] = ok_sizes
        self.addCleanup(os.environ.pop, "OK_SIZES", None)
        return self.helper("getBestAssembly.py", self.r1, self.r2, "stats.txt", self.inst + "/", "4", "8")

    def test_exits_nonzero_when_every_spades_run_fails(self):
        proc = self.best("")
        self.assertNotEqual(proc.returncode, 0, "no assembly succeeded but the helper reported success")
        self.assertIn("SPAdes", proc.stderr)

    def test_tolerates_some_failed_subsamples_and_keeps_a_good_assembly(self):
        # Behaviour kept from before #12: SPAdes may fail on some subsamples.
        proc = self.best("25")          # subsample sizes are 5, 15, 25, 35, 45
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with open(os.path.join(self.work, "scaffolds.fasta")) as fh:
            self.assertIn(">NODE_1", fh.read())
        with open(os.path.join(self.work, "stats.txt")) as fh:
            rows = fh.read().splitlines()
        # header + one row per successful run (2 passes x size 25). Values are what the code
        # computed before #12: N50 10; "longest scaffold" 19 (an existing quirk: it also counts
        # the next header line); N count 4 (includes the N in each header, as fold|grep -c did).
        self.assertEqual(rows[1:], ["0\t25\t10\t19\t4", "1\t25\t10\t19\t4"])
        # The SPAdes folders are left for the pipeline's stage 2 to remove, best effort (#412).
        self.assertEqual(sorted(d for d in os.listdir(self.work) if d.startswith("outputSpades")),
                         ["outputSpades_25_0", "outputSpades_25_1"])


class TestStage3Helpers(HelperTestCase):
    """#42: the scaffolding helpers (run from inside 3_scaffoldsOrientation/)."""

    def test_create_center_scaffold_exits_nonzero_when_bowtie2_fails(self):
        # Each fake in the env the runner names (bowtie2, samtools, lastz: current; #195, #199).
        env = lambda name: toolrunner.TOOLS[name][0]  # noqa: E731
        self.tool(env("bowtie2-build"), "python", 'exec %s "$@"' % sys.executable)
        self.tool(env("bowtie2-build"), "bowtie2-build", "pass")    # a python script, run by its env's python
        self.tool(env("bowtie2"), "bowtie2", 'echo "bowtie2: reads file is corrupt" >&2; exit 1')
        ran_after = os.path.join(self.work, "ran_after_failure")
        for later in ("samtools", "lastz"):
            self.tool(env(later), later, "touch %s" % ran_after)
        proc = self.helper("createCenterScaffold.py", "s1", self.inst + "/", "2", "8")
        self.assertNotEqual(proc.returncode, 0, "bowtie2 failed but the helper reported success")
        self.assertIn("reads file is corrupt", proc.stderr)   # bowtie2 ran and failed, not "not installed"
        self.assertFalse(os.path.exists(ran_after),
                         "the helper carried on past the failed bowtie2 instead of stopping")

    def test_gap_prediction_exits_nonzero_when_makeblastdb_fails(self):
        self.tool(toolrunner.TOOLS["makeblastdb"][0], "makeblastdb", 'echo "makeblastdb: cannot write database" >&2; exit 1')
        scaffold = self.write("longestScaffold.fasta", ">s\nACGTACGTACGT\n")
        self.write("hcmv_genomes.fasta", ">g1\nACGTACGTACGT\n")
        proc = self.helper("gapPrediction.py", scaffold, "r_1.fq", "r_2.fq", self.inst + "/")
        self.assertNotEqual(proc.returncode, 0, "makeblastdb failed but the helper reported success")
        self.assertIn("makeblastdb", proc.stderr)

    def test_scaffold_builder_exits_nonzero_when_nucmer_fails(self):
        # scaffold_builder.py wrapped everything in a bare `except:` that turned every error into
        # exit 0 (#42). Since #17 it runs on Python 3 and through the command runner.
        self.tool("condaLegacy", "nucmer", 'echo "nucmer: bad reference" >&2; exit 1')
        ran_after = os.path.join(self.work, "show_coords_ran")
        self.tool("condaLegacy", "show-coords", "touch %s" % ran_after)
        q = self.write("q.fasta", ">c1\nACGTACGTAC\n")
        r = self.write("r.fasta", ">ref\nACGTACGTAC\n")
        proc = subprocess.run(
            [sys.executable,
             os.path.join(UTILS, "scaffold_builder.py"), self.inst + "/", "-q", q, "-r", r, "-p", "sb2"],
            cwd=self.work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertNotEqual(proc.returncode, 0, "nucmer failed but scaffold_builder reported success")
        self.assertFalse(os.path.exists(ran_after), "carried on to show-coords after nucmer failed")


class TestStage4Helpers(HelperTestCase):
    """#43: consensus helpers."""

    def test_varscan_filter_exits_nonzero_when_jellyfish_fails(self):
        # Indel validation (-g 1, used by the final consensus) counts k-mers with jellyfish first.
        self.tool(toolrunner.TOOLS["jellyfish"][0], "jellyfish", 'echo "jellyfish: out of memory" >&2; exit 1')
        vcf = self.write("output.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        ref = self.write("genome.fasta", ">g\nACGTACGTACGT\n")
        proc = self.helper("varscanFilter.py", "-i", vcf, "-o", "out.vcf", "-g", "1",
                           "-1", "r_1.fq", "-2", "r_2.fq", "-r", ref, "-p", self.inst + "/")
        self.assertNotEqual(proc.returncode, 0, "jellyfish failed but the helper reported success")
        self.assertIn("jellyfish", proc.stderr)


class TestStage5Helpers(HelperTestCase):
    """#44: refine-assembly helpers."""

    def test_mask_low_coverage_sorts_ranges_numerically(self):
        # Replaces `sort -k1n,1n Nranges.txt`. A coverage gap (missing pileup rows) at ~9000 is
        # found after a low-coverage run at ~10500, so the ranges start out of order, and 9000
        # vs 10500 sorts differently as numbers and as text.
        length = 15000
        self.write("ref.fasta", ">finalScaffold\n" + "A" * length + "\n")
        rows = []
        for pos in range(1, length + 1):
            if 9000 <= pos <= 9200:
                continue                                   # no reads at all
            depth = 1 if 10500 <= pos <= 10600 else 10     # low coverage
            rows.append("finalScaffold\t%d\tA\t%d\t%s\t%s" % (pos, depth, "." * depth, "I" * depth))
        self.write("pileup.txt", "\n".join(rows) + "\n")
        proc = self.helper("maskLowCoverage.py", "ref.fasta", "pileup.txt")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with open(os.path.join(self.work, "Nranges.txt")) as fh:
            starts = [int(l.split("\t")[0]) for l in fh.read().splitlines()]
        self.assertEqual(starts, sorted(starts))
        self.assertEqual(len(starts), 2, starts)


class TestStage6Helpers(HelperTestCase):
    """#45: final-consensus helpers."""

    def test_complete_genome2_stops_when_lastz_fails(self):
        self.tool(toolrunner.TOOLS["lastz"][0], "lastz", 'echo "lastz: bad target" >&2; exit 1')
        # the pipeline copies biomodule.py into the stage folder before running this helper
        shutil.copy(os.path.join(REPO, "src", "scripts", "utils", "biomodule.py"), self.work)
        self.write("finalScaffold.fasta", ">finalScaffold\n" + "ACGT" * 2000 + "\n")
        # ...and runs its own copy from there (python3 completeGenome2.py ...), so do the same
        shutil.copy(os.path.join(UTILS, "completeGenome2.py"), self.work)
        proc = subprocess.run([sys.executable, "completeGenome2.py", self.inst + "/", "finalScaffold.fasta", "0",
                               "r_1.fq", "r_2.fq", "none", "none", "8"],
                              cwd=self.work, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True)
        self.assertNotEqual(proc.returncode, 0, "lastz failed but the helper reported success")
        self.assertIn("lastz", proc.stderr)
        # Its next step copies joinScaffolds_careful.py here: it must not get that far.
        self.assertFalse(os.path.exists(os.path.join(self.work, "joinScaffolds_careful.py")),
                         "carried on past the failed lastz")


if __name__ == "__main__":
    unittest.main()
