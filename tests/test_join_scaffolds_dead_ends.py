"""#429, #430: stage 5's gap joiners must end an elongation that has nothing left to work with,
instead of crashing.

Why this exists
---------------
Each gap is filled by elongating from one **flank** towards the other, a cycle at a time, adding the
reads that hang off the end of what has been built. When the reads run out the joiners are meant to
stop: they print an `EXTENSION STOPPED` line, write the piece they have and exit 0, and the caller
(`assemblypipeline._scaffold`) leaves the gap open and reports it. Two ways of running out crashed
instead, and `run_best_effort` swallowed the traceback, so the gap's diagnosis in the clinical runs
was a Python traceback rather than a reason:

- **#429**: cd-hit clusters nothing, because no read hangs off the flank at all.
- **#430**: cap3 assembles no contig from the reads at the flank, in either joiner.

Neither crash cost sequence: re-running stage 5 with and without the guards on three clinical samples
closed no extra gap and changed no genome. These tests pin the dead ends, not an outcome.

Each test runs the real joiner as a subprocess against a throwaway installation directory whose tools
are small shell scripts, so no bioinformatics toolchain is needed (the pattern of
`test_assembly_helpers_fail_loudly.py`).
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

FLANK = 1000          # a flank is 1,000 bases (extractSeqByRange in _scaffold)
SEED = 700            # what the joiners elongate from: startingSeq[-1800:-300] of a 1,000-base flank

# A SAM whose reads hang off the end of the seed: CIGAR <match>M<clip>S, mate mapped, no homopolymer
# at the end, and match end past len(reference)-3, so the joiners collect them as soft-clipped.
SOFT_CLIPPED_SAM = "@HD\tVN:1.6\n" + "".join(
    "r%d\t99\ttoElong\t600\t42\t120M30S\t=\t650\t150\t%s\t%s\n"
    % (i, ("ACGTTGCA" * 19)[:150], "I" * 150) for i in range(5))

# Nothing hangs off the flank: the scan finds no soft-clipped read, so unmapped.fasta ends up empty
# and cd-hit clusters nothing (#429).
EMPTY_SAM = "@HD\tVN:1.6\n"

FAKE_BOWTIE2 = r'''
out=""; prev=""
for a in "$@"; do [ "$prev" = "-S" ] && out="$a"; prev="$a"; done
printf '%s' "$SAM" > "$out"
'''

# cd-hit-est -d 0 -i IN -o OUT: writes OUT and OUT.clstr. With no sequence in, it clusters nothing
# and the .clstr file is empty, as the real one is.
FAKE_CDHIT = r'''
in=""; out=""; prev=""
for a in "$@"; do
  [ "$prev" = "-i" ] && in="$a"
  [ "$prev" = "-o" ] && out="$a"
  prev="$a"
done
cp "$in" "$out"
: > "$out.clstr"
if grep -q '^>' "$in"; then
  echo ">Cluster 0" > "$out.clstr"
  grep '^>' "$in" | sed 's/^>//' | awk '{print NR-1"\t150nt, >"$0"... *"}' >> "$out.clstr"
fi
'''

# cap3 FILE: the contigs file it leaves is what the joiners read. $CAP3_CONTIGS says what goes in it;
# empty means cap3 assembled nothing (#430).
FAKE_CAP3 = r'''
printf '%s' "$CAP3_CONTIGS" > "$1.cap.contigs"
'''

# makeblastdb refuses a FASTA whose sequence is empty, as the real one does ("No sequences added").
FAKE_MAKEBLASTDB = r'''
in=""; prev=""
for a in "$@"; do [ "$prev" = "-in" ] && in="$a"; prev="$a"; done
if ! grep -v '^>' "$in" | grep -q '[ACGTNacgtn]'; then
  echo "BLAST Database creation error: No sequences added" >&2
  exit 1
fi
'''

FAKE_BLASTN = r'''
out=""; prev=""
for a in "$@"; do [ "$prev" = "-out" ] && out="$a"; prev="$a"; done
printf '%s' "$BLAST_HITS" > "$out"
'''

# The fallback joiner collects the mate-unmapped reads instead of the soft-clipped ones, through
# samtools -> bedtools bamtofastq -> fastq_to_fasta, so those three need fakes too.
FAKE_SAMTOOLS = r'''
for a in "$@"; do last="$a"; done
cat "$last"
'''

FAKE_BEDTOOLS = r'''
out=""; prev=""
for a in "$@"; do [ "$prev" = "-fq" ] && out="$a"; prev="$a"; done
i=0
: > "$out"
while [ $i -lt 5 ]; do
  printf '@u%d\n%s\n+\n%s\n' "$i" "ACGTTGCAACGTTGCAACGTTGCAACGTTGCA" "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII" >> "$out"
  i=$((i+1))
done
'''

FAKE_FASTQ_TO_FASTA = r'''
in=""; out=""; prev=""
for a in "$@"; do
  [ "$prev" = "-i" ] && in="$a"
  [ "$prev" = "-o" ] && out="$a"
  prev="$a"
done
awk 'NR%4==1{sub(/^@/,">");print} NR%4==2{print}' "$in" > "$out"
'''


class JoinerTestCase(unittest.TestCase):
    """A throwaway install whose tools are shell scripts, and a work folder to run a joiner in."""

    def setUp(self):
        self.inst = tempfile.mkdtemp(prefix="joiner_inst_")
        self.work = tempfile.mkdtemp(prefix="joiner_work_")
        self.addCleanup(shutil.rmtree, self.inst)
        self.addCleanup(shutil.rmtree, self.work)
        os.makedirs(os.path.join(self.inst, "src"))
        os.symlink(os.path.join(REPO, "src", "scripts"), os.path.join(self.inst, "src", "scripts"))
        os.symlink(os.path.join(REPO, "data"), os.path.join(self.inst, "data"))
        # _refine_assembly copies the joiners and biomodule.py into 5_refineAssembly and runs them
        # from there, so biomodule is found beside the script. Copied here for the same reason.
        shutil.copy(os.path.join(REPO, "src", "scripts", "utils", "biomodule.py"), self.work)
        for joiner in ("joinScaffolds_careful.py", "joinScaffolds.py"):
            shutil.copy(os.path.join(UTILS, joiner), self.work)
        env = lambda name: toolrunner.TOOLS[name][0]   # noqa: E731
        # bowtie2-build is run as `<env>/bin/python <env>/bin/bowtie2-build` (toolrunner.TOOLS), so the
        # env's python has to run the fake, which is a shell script like the rest.
        self.tool(env("bowtie2-build"), "python", 'exec /bin/sh "$@"')
        self.tool(env("bowtie2-build"), "bowtie2-build", "")
        self.tool(env("bowtie2"), "bowtie2", FAKE_BOWTIE2)
        self.tool(env("cd-hit-est"), "cd-hit-est", FAKE_CDHIT)
        self.tool(env("cap3"), "cap3", FAKE_CAP3)
        self.tool(env("makeblastdb"), "makeblastdb", FAKE_MAKEBLASTDB)
        self.tool(env("blastn"), "blastn", FAKE_BLASTN)
        self.tool(env("samtools"), "samtools", FAKE_SAMTOOLS)
        self.tool(env("bedtools"), "bedtools", FAKE_BEDTOOLS)
        self.tool(env("fastq_to_fasta"), "fastq_to_fasta", FAKE_FASTQ_TO_FASTA)
        self.write("flank_a.txt", ">flankA\n%s\n" % ("ACGTTGCA" * 125)[:FLANK])
        self.write("flank_b.txt", ">flankB\n%s\n" % ("TTGCAACG" * 125)[:FLANK])
        self.write("reads_1.fastq", "@r/1\nACGT\n+\nIIII\n")
        self.write("reads_2.fastq", "@r/2\nACGT\n+\nIIII\n")

    def tool(self, env, name, script):
        bindir = os.path.join(self.inst, "src", env, "bin")
        os.makedirs(bindir, exist_ok=True)
        path = os.path.join(bindir, name)
        with open(path, "w") as fh:
            fh.write("#!/bin/sh\n" + script + "\n")
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)

    def write(self, name, text):
        path = os.path.join(self.work, name)
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def join(self, script, sam=SOFT_CLIPPED_SAM, contigs="", hits=""):
        """Run a joiner on flank_a -> flank_b, as _scaffold runs it."""
        environment = dict(os.environ, SAM=sam, CAP3_CONTIGS=contigs, BLAST_HITS=hits)
        return subprocess.run(
            [sys.executable, os.path.join(self.work, script), "join", "reads_1.fastq", "reads_2.fastq",
             "flank_a.txt", "f", "flank_b.txt", "f", self.inst + os.sep, "1"],
            cwd=self.work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
            env=environment)

    def joined_pieces(self):
        """The joined_* files the joiner left, which is what tells _scaffold a gap was closed."""
        return sorted(n for n in os.listdir(self.work) if n.startswith("joined_"))


class TestNothingToElongateWith(JoinerTestCase):
    """#429: no read hangs off the flank, so cd-hit clusters nothing."""

    def test_careful_joiner_ends_when_cd_hit_clusters_nothing(self):
        proc = self.join("joinScaffolds_careful.py", sam=EMPTY_SAM)
        self.assertNotIn("KeyError", proc.stderr, "crashed instead of ending the elongation (#429)")
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        self.assertEqual([n for n in self.joined_pieces() if "W_WARNING" not in n], [],
                         "no gap was closed, so no joined piece may be left for _scaffold to splice")


class TestCap3AssemblesNoContig(JoinerTestCase):
    """#430: reads hang off the flank, but cap3 assembles no contig from them."""

    # One hit per soft-clipped read, placed past the end of the seed so the joiners feed the read to
    # cap3: query, subject, identity, ..., subject start/end (fields 9 and 10), e-value, bitscore.
    HITS = "".join("r%d\ttoElong\t99.0\t150\t0\t0\t1\t150\t%d\t%d\t0.0\t300\n"
                   % (i, SEED - 40, SEED) for i in range(5))

    def test_careful_joiner_ends_when_cap3_assembles_nothing(self):
        proc = self.join("joinScaffolds_careful.py", contigs="", hits=self.HITS)
        self.assertNotIn("No sequences added", proc.stderr,
                         "ran makeblastdb on an empty tempScaffold.fasta instead of ending (#430)")
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        self.assertEqual([n for n in self.joined_pieces() if "W_WARNING" not in n], [],
                         "no gap was closed, so no joined piece may be left for _scaffold to splice")

    def test_fallback_joiner_ends_when_cap3_assembles_nothing(self):
        # The fallback is what _scaffold tries next, so it has to end the same way: in the clinical
        # run it crashed here on 27 of the 36 gaps the careful joiner had already crashed on.
        proc = self.join("joinScaffolds.py", contigs="", hits=self.HITS)
        self.assertNotIn("No sequences added", proc.stderr,
                         "ran makeblastdb on an empty tempScaffold.fasta instead of ending (#430)")
        self.assertEqual(proc.returncode, 0, proc.stderr[-2000:])
        self.assertEqual([n for n in self.joined_pieces() if "W_WARNING" not in n], [],
                         "no gap was closed, so no joined piece may be left for _scaffold to splice")


if __name__ == "__main__":
    unittest.main()
