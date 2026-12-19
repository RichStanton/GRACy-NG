"""Stage 3's ragout recipe scaffolds a fragmented assembly (#407, ADR-0015).

Ragout runs one stage per block size and **the largest size sets the frame**: `merge_iters` only
inserts smaller-scale contigs *between* contigs already placed at the largest scale, never past a
scaffold's ends and never into a new scaffold. A contig shorter than the largest block has no block of
that size, so with the default 5000, 500, 100 a fragmented assembly loses most of itself: in the
maintainer's clinical run four samples crashed with "Permutations file is empty" (no contig reached
5 kb at all) and four more delivered genomes of 94-211 kb.

The shipped recipe therefore sets `.blocks = 500,100`. HCMV is one ~235 kb chromosome scaffolded
against a close reference, so ragout's large-block protection against repeats is not needed.

These tests run the real ragout on contigs cut from a published HCMV genome at test time (no new data
in the repo), with a fixed seed.
"""

import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import scaffoldcheck  # noqa: E402
import toolrunner  # noqa: E402
from toolpath import tool_path_env  # noqa: E402

GENOMES = os.path.join(REPO, "data", "merlinReference", "hcmv_genomes.fasta")
REFERENCE = os.path.join(REPO, "data", "merlinReference", "hcmv_genome.fasta")
RECIPE = os.path.join(REPO, "src", "scripts", "assembly", "utils", "genome_recepie.rcp")
RAGOUT = os.path.join(REPO, "src", toolrunner.TOOLS["ragout"][0], "bin", "ragout")
TOWNE = "FJ616285.1"   # Human herpesvirus 5 strain Towne, complete genome


def published_genome(accession):
    sequence, keep = [], False
    with open(GENOMES) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    break
                keep = line[1:].split()[0] == accession
            elif keep:
                sequence.append(line.strip())
    return "".join(sequence)


def contigs(path, seed=407, low=1000, high=4500, long_contigs=0):
    """Cut Towne into contigs of `low`-`high` bp, plus `long_contigs` of 8-9 kb, as a fragmented
    assembly looks: many short contigs and a few long ones. Returns their total length."""
    genome = published_genome(TOWNE)
    rnd = random.Random(seed)
    lengths = [rnd.randint(8000, 9000) for _ in range(long_contigs)]
    while sum(lengths) < len(genome):
        lengths.append(rnd.randint(low, high))
    rnd.shuffle(lengths)
    pieces, at = [], 0
    for length in lengths:
        if at >= len(genome):
            break
        pieces.append(genome[at:at + length])
        at += length
    with open(path, "w") as fh:
        for number, piece in enumerate(pieces, 1):
            fh.write(">NODE_%d_length_%d_cov_30.0\n%s\n" % (number, len(piece), piece))
    return sum(len(p) for p in pieces)


@unittest.skipUnless(os.path.isfile(RAGOUT), "ragout is not installed (run install.sh)")
class TheShippedRecipe(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="ragout407_")
        self.addCleanup(shutil.rmtree, self.dir)

    def scaffold(self, **cut):
        """Run the real ragout with the shipped recipe on the cut contigs. Returns (scaffold, the
        contigs' total length), or (None, total) with ragout's error in self.error."""
        shutil.copy(REFERENCE, self.dir)
        total = contigs(os.path.join(self.dir, "contigs.fasta"), **cut)
        with open(RECIPE) as fh:   # the shipped recipe, pointed at the fixture
            recipe = [l for l in fh if not l.startswith("scaffolds.fasta")]
        with open(os.path.join(self.dir, "recipe.rcp"), "w") as fh:
            fh.write("".join(recipe) + "scaffolds.fasta = contigs.fasta\n")
        done = subprocess.run([RAGOUT, "--overwrite", "recipe.rcp"], cwd=self.dir,
                              # ragout calls bare `sibelia`, as it does under the runner (#33)
                              env=tool_path_env(REPO + "/"),
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.error = done.stderr
        out = os.path.join(self.dir, "ragout-out", "scaffolds_scaffolds.fasta")
        if not os.path.isfile(out):
            return None, total
        with open(out) as fh:
            fh.readline()
            sequence = []
            for line in fh:
                if line.startswith(">"):
                    break
                sequence.append(line.strip())
        return "".join(sequence), total

    def test_a_fragmented_assembly_keeps_nearly_all_of_itself(self):
        # 3 contigs of 25 kb reach 5 kb, as the clinical sample that scaffolded to 18,720 bp had.
        # With the default recipe those 3 set the frame and the other 74 go unplaced.
        scaffold, total = self.scaffold(long_contigs=3)
        self.assertIsNotNone(scaffold, self.error)
        self.assertGreaterEqual(scaffoldcheck.known_bases(scaffold), 0.90 * total)

    def test_an_assembly_with_no_long_contig_scaffolds_instead_of_crashing(self):
        # no contig reaches 5 kb: the default recipe's permutations file is empty and ragout exits
        scaffold, total = self.scaffold(long_contigs=0)
        self.assertIsNotNone(scaffold, self.error)
        self.assertGreaterEqual(scaffoldcheck.known_bases(scaffold), 0.90 * total)

    def test_contigs_too_short_for_any_block_fail_as_no_contig_placed(self):
        # under 500 bp there is no block of either size; the pipeline reports 0 known bases (#407)
        scaffold, _total = self.scaffold(low=200, high=450)
        self.assertIsNone(scaffold)
        self.assertTrue(scaffoldcheck.nothing_placed(RuntimeError(self.error)), self.error)


if __name__ == "__main__":
    unittest.main()
