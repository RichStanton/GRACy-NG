"""The headless annotation pipeline (src/scripts/utils/annotationpipeline.py), #136 / ADR-0007.

These run without Qt or the toolchain, so they run in CI (Biopython only). A genome whose FASTA file
isn't there fails in stage "gene models" when it's read, before any tool runs, the same with or
without the toolchain installed: enough to drive the batch end to end.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UTILS = os.path.join(REPO, "src", "scripts", "utils")
sys.path.insert(0, UTILS)

import batch  # noqa: E402
import annotationpipeline as ap  # noqa: E402
import toolrunner  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_toolrunner import FakeInstall  # noqa: E402


class Batch(unittest.TestCase):
    """A batch folder, a scratch folder and a caller's folder, each empty to start with."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.genomes = os.path.join(self.dir, "genomes")
        self.batch_dir = os.path.join(self.dir, "out")
        self.scratch = os.path.join(self.dir, "scratch")
        self.caller = os.path.join(self.dir, "caller")
        for d in (self.genomes, self.scratch, self.caller):
            os.mkdir(d)
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        os.chdir(self.caller)
        self.addCleanup(os.environ.__setitem__, "PATH", os.environ.get("PATH", ""))
        self.lines = []

    def missing(self, name):
        """A genome path with no file behind it: fails when the stage reads it."""
        return os.path.join(self.genomes, name)

    def settings(self, **overrides):
        values = dict(batch_dir=self.batch_dir, installation_directory=REPO + "/", scratch_dir=self.scratch)
        values.update(overrides)
        return ap.RunSettings(**values)

    def run_batch(self, genomes, on_sample=None, **overrides):
        return ap.annotate_batch(list(genomes), self.settings(**overrides), log=self.lines.append,
                                 on_sample=on_sample)

    def out(self, name):
        return os.path.join(self.batch_dir, name)


class NoWindowNeeded(unittest.TestCase):

    def test_importing_the_pipeline_loads_no_qt(self):
        # A fresh interpreter: this test process may have loaded Qt for other tests.
        code = ("import sys; sys.path.insert(0, %r); import annotationpipeline; "
                "print(sorted(m for m in sys.modules if m.split('.')[0] in ('PyQt5', 'matplotlib')))" % UTILS)
        out = subprocess.run([sys.executable, "-c", code], stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertEqual(out.stdout.strip(), "[]")



class OneGenome(Batch):
    """#234: annotate_one runs one genome as the batch does, returning its SampleResult, so the
    one-command runner records each genome as the window does (marker, stage, warnings)."""

    def test_a_failed_genome_gets_its_marker_and_stage(self):
        result = ap.annotate_one(self.missing("g1.fasta"), self.settings(), log=self.lines.append)
        self.assertEqual((result.name, result.ok, result.stage), ("g1.fasta", False, "gene models"))
        self.assertEqual(result.marker, self.out("g1.fasta_FAILED"))
        self.assertTrue(os.path.isfile(result.marker))
        self.assertTrue(any("Genome g1.fasta FAILED in stage gene models" in l for l in self.lines))
        self.assertEqual(os.getcwd(), self.caller)

    def test_a_completed_genome_keeps_its_warnings(self):
        def completed(genome, ctx, settings, log, outputFolder, on_sample=None):
            ctx.name = "g.fasta"
            ctx.sample_dir = outputFolder
            ctx.logFile = open(os.path.join(outputFolder, "g.fasta_logFile.txt"), "w")
            ctx.files.append(ctx.logFile)
            ctx.warnings.append("a warning")
        real = ap._annotate_genome
        ap._annotate_genome = completed
        self.addCleanup(setattr, ap, "_annotate_genome", real)
        result = ap.annotate_one(self.missing("g.fasta"), self.settings())
        self.assertEqual((result.name, result.ok, result.warnings), ("g.fasta", True, ["a warning"]))
        self.assertEqual(os.getcwd(), self.caller)

    def test_the_batch_runs_each_genome_through_it(self):
        seen = []
        real = ap.annotate_one

        def spy(genome, settings, log=print, on_sample=None):
            seen.append(genome)
            return real(genome, settings, log, on_sample)
        ap.annotate_one = spy
        self.addCleanup(setattr, ap, "annotate_one", real)
        a, b = self.missing("a.fasta"), self.missing("b.fasta")
        self.run_batch([a, b])
        self.assertEqual(seen, [a, b])

class ABatch(Batch):

    def test_a_failed_genome_and_the_batch_carries_on(self):
        results = self.run_batch([self.missing("g1.fasta"), self.missing("g2.fasta")])
        self.assertEqual([(r.name, r.ok, r.stage) for r in results],
                         [("g1.fasta", False, "gene models"), ("g2.fasta", False, "gene models")])
        self.assertTrue(os.path.isfile(self.out("g1.fasta_FAILED")))
        self.assertTrue(os.path.isfile(self.out("g2.fasta_FAILED")))
        self.assertTrue(os.path.isfile(self.out("g1.fasta_logFile.txt")))
        with open(self.out(batch.SUMMARY_NAME)) as fh:
            self.assertIn("0 of 2 samples completed", fh.read())
        self.assertTrue(any("Genome g1.fasta FAILED in stage gene models" in l for l in self.lines))
        self.assertEqual(self.lines[-1], "\n\nAnnotations completed!\n")

    def test_a_completed_genomes_result_has_its_log(self):
        # #162: recorded with batch.record_success, as every other module's completed samples are.
        # A completed genome needs the toolchain, so the genome is a stand-in that sets up its context
        # as the real one does; the batch's recording is what's tested.
        def completed(genome, ctx, settings, log, outputFolder, on_sample=None):
            ctx.name = "g.fasta"
            ctx.sample_dir = outputFolder
            ctx.logFile = open(os.path.join(outputFolder, "g.fasta_logFile.txt"), "w")
            ctx.files.append(ctx.logFile)
        real = ap._annotate_genome
        ap._annotate_genome = completed
        self.addCleanup(setattr, ap, "_annotate_genome", real)
        results = self.run_batch([self.missing("g.fasta")])
        self.assertEqual([(r.name, r.ok, r.log) for r in results], [("g.fasta", True, self.out("g.fasta_logFile.txt"))])

    def test_the_genomes_run_in_selection_order(self):
        results = self.run_batch([self.missing("zeta.fasta"), self.missing("alpha.fasta")])
        self.assertEqual([r.name for r in results], ["zeta.fasta", "alpha.fasta"])

    def test_each_genome_is_announced_first(self):
        seen = []

        def on_sample(genome):   # before anything else: no log file and no start line yet
            seen.append((genome, os.path.exists(self.out(os.path.basename(genome) + "_logFile.txt")), len(self.lines)))
        b, a = self.missing("b.fasta"), self.missing("a.fasta")
        self.run_batch([b, a], on_sample=on_sample)
        self.assertEqual([(g, exists) for g, exists, _ in seen], [(b, False), (a, False)])
        self.assertEqual(seen[0][2], 0)
        self.assertEqual(self.lines[0], "Starting annotation on sample b.fasta....\n")

    def test_it_works_in_the_scratch_folder_and_gives_the_callers_folder_back(self):
        self.run_batch([self.missing("g.fasta")])
        self.assertEqual(os.getcwd(), self.caller)
        self.assertEqual(os.listdir(self.caller), [])
        # The gene-model files are opened where the pipeline works; a failed genome's stay there, with
        # input/, where its copy goes (#160; empty: the genome isn't there to copy).
        self.assertEqual(sorted(os.listdir(self.scratch)),
                         ["g.fasta_annotation.gff", "g.fasta_annotationWarnings.txt", "g.fasta_cds.fasta",
                          "g.fasta_proteins.fasta", "input"])

    def test_the_callers_folder_is_given_back_when_the_batch_raises(self):
        def stop(genome):   # Ctrl-C still stops the run: the batch catches only Exception
            raise KeyboardInterrupt
        with self.assertRaises(KeyboardInterrupt):
            self.run_batch([self.missing("g.fasta")], on_sample=stop)
        self.assertEqual(os.getcwd(), self.caller)

    def test_annotate_genome_raises_what_failed_it(self):
        with self.assertRaises(FileNotFoundError):
            ap.annotate_genome(self.missing("g.fasta"), self.settings(), log=self.lines.append)
        self.assertEqual(os.getcwd(), self.caller)
        self.assertTrue(os.path.isfile(self.out("g.fasta_logFile.txt")))


class TheInputsAreCheckedFirst(Batch):
    """Today's two checks before a run (#136 decision 3), in today's order, with today's texts."""

    FILES = ("No genome files has been selected.",
             "You should select at least one genome sequence to annotate in fasta format.\n ")
    OUTPUT = ("An output folder should be selected.",
              "You should open the folder where all the produced output files will be saved")

    def problems(self, genomes=None, **overrides):
        genomes = [self.missing("g.fasta")] if genomes is None else genomes
        return [(p.text, p.detail) for p in ap.check_inputs(genomes, self.settings(**overrides))]

    def test_good_inputs(self):
        self.assertEqual(self.problems(), [])

    def test_a_blank_output_folder_is_no_folder(self):
        # #150: the entry's placeholder isn't text, so "" (or spaces) is the only "no folder".
        for blank in ("", "   "):
            with self.subTest(batch_dir=blank):
                self.assertEqual([t for t, _ in self.problems(batch_dir=blank)], ["An output folder should be selected."])
        self.assertEqual(self.problems(batch_dir="results"), [])

    def test_each_check_and_their_order(self):
        self.assertEqual(self.problems(genomes=[]), [self.FILES])
        self.assertEqual(self.problems(batch_dir=""), [self.OUTPUT])
        self.assertEqual(self.problems(genomes=[], batch_dir=""), [self.FILES, self.OUTPUT])

    def test_an_output_folder_blast_cant_handle(self):   # #284
        for bad, why in (("my run", "a space"), ("a:b", '":"'), ("a\\b", "a backslash"), ('a"b', "a double quote")):
            with self.subTest(bad=bad):
                (text, detail), = self.problems(batch_dir=os.path.join(self.dir, bad))
                self.assertIn("The output folder's path contains " + why, text)
                self.assertIn("the annotation tools can't handle", text)
                self.assertIn("letters without accents", detail)

    def test_an_output_folder_only_assembly_refuses_is_fine(self):
        self.assertEqual(self.problems(batch_dir=os.path.join(self.dir, "Zoë&(b)")), [])

    def test_annotate_batch_refuses_it_too_and_writes_nothing(self):
        with self.assertRaises(ValueError) as caught:
            self.run_batch([self.missing("g.fasta")], batch_dir=os.path.join(self.dir, "my run"))
        self.assertIn("contains a space", str(caught.exception))
        self.assertFalse(os.path.exists(os.path.join(self.dir, "my run")))
        self.assertEqual(self.lines, [])

    def test_annotate_batch_raises_before_anything_runs_or_is_written(self):
        with self.assertRaises(ValueError) as caught:
            self.run_batch([], batch_dir="")
        self.assertIn("No genome files", str(caught.exception))
        self.assertIn("output folder", str(caught.exception))
        self.assertFalse(os.path.exists(self.out("")) and os.listdir(self.batch_dir))
        self.assertEqual(os.listdir(self.scratch), [])
        self.assertEqual(self.lines, [])


class Runner:
    """Records the tools it's asked to run, and runs none."""

    def __init__(self):
        self.calls = []

    def run(self, *args, **kwargs):
        self.calls.append(args)


class GenomesCalledAnything(Batch):
    """#284: makeblastdb can't read a file with a space in its name, so the scratch folder's copy has a plain
    one. The outputs and messages keep the user's file name."""

    NAMES = ("my genome (1).fasta", "g[1].fasta", "it's \"g\"*?.fasta", "gén:ome & co.fasta")

    def genome(self, name, text=">g\nACGT\n"):
        path = os.path.join(self.genomes, name)
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def stages_do_nothing(self):
        """The genome completes without a tool; its copy is recorded."""
        self.copies = []
        for stage in ("_gene_models", "_lncrna"):
            self.patch(stage, lambda *args: None)
        self.patch("_proteins", lambda ctx, *args: [fh.close() for fh in ctx.files[:4]])
        self.patch("_refine_gff", lambda suffixName: None)
        real = ap._input_copy
        self.patch("_input_copy", lambda *args: self.copies.append(real(*args)) or self.copies[-1])

    def patch(self, name, value):
        patcher = mock.patch.object(ap, name, value)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_the_copy_has_a_plain_name_and_the_outputs_the_users(self):
        self.stages_do_nothing()
        for name in self.NAMES:
            with self.subTest(name=name):
                shutil.rmtree(self.batch_dir, ignore_errors=True)
                os.mkdir(self.batch_dir)
                with open(self.out(name + "_FAILED"), "w") as fh:   # an earlier run's marker goes
                    fh.write("old\n")
                result = ap.annotate_one(self.genome(name), self.settings(), log=self.lines.append)
                self.assertTrue(result.ok, result.reason)
                self.assertEqual(result.name, name)
                self.assertEqual(self.copies[-1], os.path.join("input", "genome.fasta"))
                self.assertEqual(sorted(os.listdir(self.batch_dir)), sorted(
                    name + end for end in ("_annotation.gff", "_annotationWarnings.txt", "_cds.fasta",
                                           "_proteins.fasta", "_logFile.txt", "_tools.log")))

    def test_a_genome_file_error_names_the_users_file(self):
        result = ap.annotate_one(self.genome("my genome.fasta", ""), self.settings(), log=self.lines.append)
        self.assertEqual((result.ok, result.stage), (False, "gene models"))
        self.assertIn("my genome.fasta is empty", result.reason)

    REAL_TOOLS = toolrunner.ToolRunner(REPO + "/").argv("makeblastdb")[0]

    @unittest.skipUnless(os.path.exists(REAL_TOOLS), "toolchain not installed (no %s)" % REAL_TOOLS)
    def test_the_real_blast_and_exonerate_take_it(self):
        # One of GRACy's own genes in a genome with the name this failed on.
        install = os.path.join(self.dir, "install") + "/"
        db = install + "src/scripts/annotation/proteinDB/"
        os.makedirs(db)
        shutil.copy(os.path.join(REPO, "src", "scripts", "annotation", "proteinDB", "UL83_models.fasta"), db)
        name = "my genome (1).fasta"
        genome = os.path.join(self.genomes, name)
        shutil.copy(os.path.join(REPO, "data", "merlinReference", "hcmv_genome.fasta"), genome)
        ctx = batch.SampleContext(name)
        os.chdir(self.scratch)
        files = [open(n, "w") for n in ("gff", "warn", "cds", "log")]
        quiet = type("QuietLog", (), {"record": lambda self, *a, **k: None})()
        copy = ap._input_copy(ctx, genome)
        ap._gene_models(ctx, copy, [], name, *files, toolrunner.ToolRunner(REPO + "/", log=quiet), install,
                        self.lines.append)
        for fh in files:
            fh.close()
        with open("gff") as fh:
            self.assertIn("ID=UL83_gene", fh.read())
        self.assertEqual(ctx.warnings, [])


class NoLocusStopsTheRest(Batch):
    """#167: the loop over the loci used to end when a negative-strand gene's downstream start-codon
    search ended on a stop codon: that check (master's annotationQt.py line 453) sat outside the search's
    own loop, and the move (#136) kept it as `return True` from the locus. Now the check is inside the
    loop, as in the other three searches, and every locus is annotated."""

    def test_every_locus_is_annotated_whatever_one_returns(self):
        install = os.path.join(self.dir, "install") + "/"
        db = install + "src/scripts/annotation/proteinDB/"
        os.makedirs(db)
        for locus in ("UL1", "UL2", "UL3"):
            open(db + locus + "_models.fasta", "w").close()
        genome = os.path.join(self.genomes, "g.fasta")
        with open(genome, "w") as fh:
            fh.write(">g\nACGT\n")
        order = [f for f in os.listdir(db) if f.endswith("_models.fasta")]
        seen = []

        def locus(f, *args):
            seen.append(f)
            return True if f == order[1] else None
        self.patch_locus(locus)
        ap._gene_models(batch.SampleContext("g.fasta"), genome, [], "g.fasta", None, None, None, None,
                        Runner(), install, self.lines.append)
        self.assertEqual(seen, sorted(order))   # #246

    def test_a_genome_with_no_fasta_records_fails_before_any_tool(self):
        # #136 kept this from being an UnboundLocalError, leaving makeblastdb to reject the file. Since
        # #225 annotation's input check refuses it first: GenomeFileError in stage "gene models" (the
        # smoke test's broken.fasta), with no tool run and no locus reached.
        install = os.path.join(self.dir, "install") + "/"
        db = install + "src/scripts/annotation/proteinDB/"
        os.makedirs(db)
        open(db + "UL1_models.fasta", "w").close()
        genome = os.path.join(self.genomes, "broken.fasta")
        with open(genome, "w") as fh:
            fh.write("this is not a FASTA file\n")
        seen = []
        self.patch_locus(lambda f, *args: seen.append(f))
        runner = Runner()
        ctx = batch.SampleContext("broken.fasta")
        with self.assertRaises(ap.GenomeFileError):
            ap._gene_models(ctx, genome, [], "broken.fasta", None, None, None, None,
                            runner, install, self.lines.append)
        self.assertEqual(ctx.stage, "gene models")
        self.assertEqual(runner.calls, [])
        self.assertEqual(seen, [])

    def patch_locus(self, fake):
        old = ap._annotate_locus
        ap._annotate_locus = fake
        self.addCleanup(setattr, ap, "_annotate_locus", old)

    def test_no_locus_returns_true_any_more(self):
        with open(os.path.join(UTILS, "annotationpipeline.py")) as fh:
            self.assertEqual(fh.read().count("return True"), 0)


class TheLociRunInSortedOrder(Batch):
    """#246: the loci ran in os.listdir() order, which differs between filesystems (a GitHub runner's
    ext4 isn't the dev box's), so the GFF, CDS and protein files listed the same records in a different
    order on each machine. They run in sorted file-name order: the same files on every machine."""

    def test_whatever_order_the_folder_lists_them_in(self):
        install = os.path.join(self.dir, "install") + "/"
        db = install + "src/scripts/annotation/proteinDB/"
        os.makedirs(db)
        listed = ["UL2_models.fasta", "RL13_models.fasta", "lncRNAs.fasta", "RL1_models.fasta",
                  "UL10_models.fasta.phr", "UL10_models.fasta"]
        for name in listed:
            open(db + name, "w").close()
        genome = os.path.join(self.genomes, "g.fasta")
        with open(genome, "w") as fh:
            fh.write(">g\nACGT\n")
        seen = []
        with mock.patch.object(ap, "_annotate_locus", lambda f, *args: seen.append(f)), \
                mock.patch.object(ap, "listdir", lambda path: list(listed)):
            ap._gene_models(batch.SampleContext("g.fasta"), genome, [], "g.fasta", None, None, None, None,
                            Runner(), install, self.lines.append)
        self.assertEqual(seen, ["RL13_models.fasta", "RL1_models.fasta", "UL10_models.fasta", "UL2_models.fasta"])


# A genome with two loci, B a real one-exon gene (ATG, nine GCT, TAA at 4..36), A another at 43..75.
MISSING_GENOME = "CCC" + "ATG" + "GCT" * 9 + "TAA" + "CCCCCC" + "ATG" + "GCT" * 9 + "TAA" + "GGG"
ALIGNMENT = """Command line: [exonerate --model protein2genome tempFasta.fasta g.fasta]
Hostname: [stub]

C4 Alignment:
------------
         Query: %(locus)s
        Target: g
         Model: protein2genome:local
     Raw score: 50
   Query range: 0 -> 10
  Target range: %(start0)d -> %(end)d

# --- START OF GFF DUMP ---
#
#
# seqname source feature start end score strand frame attributes
#
#
#
#
#
#
#
g\texonerate:protein2genome:local\tgene\t%(start)d\t%(end)d\t50\t%(strand)s\t.\tgene_id 1 ; sequence %(locus)s
g\texonerate:protein2genome:local\tcds\t%(start)d\t%(end)d\t.\t%(strand)s\t.\t.
%(exons)s# --- END OF GFF DUMP ---
-- completed exonerate analysis
"""
NO_ALIGNMENT = """Command line: [exonerate --model protein2genome tempFasta.fasta g.fasta]
Hostname: [stub]
-- completed exonerate analysis
"""
SPAN = {"A": (43, 72), "B": (4, 33)}
EXON = "g\texonerate:protein2genome:local\texon\t%d\t%d\t.\t%s\t.\t%s\n"


def exons(start, end, attributes=None, strand="+"):
    """The GFF dump's exon lines: the span cut into len(attributes) touching exons (the same CDS), each
    with its attributes; one exon with no frameshift by default."""
    attributes = attributes or ["insertions 0 ; deletions 0"]
    step = (end - start + 1) // len(attributes)
    lines = []
    for i, attribute in enumerate(attributes):
        last = end if i == len(attributes) - 1 else start + step * (i + 1) - 1
        lines.append(EXON % (start + step * i, last, strand, attribute))
    return "".join(lines)


class CannedTools:
    """tblastn and exonerate as a stub: canned outputs per locus (A's from `a`), no tool run. Each locus's
    hit and model span `span[locus]` on `strand`; A's tblastn hit has e-value `a_evalue`."""

    def __init__(self, a, attributes=None, span=None, strand="+", a_evalue="1e-30", a_hits=(), fails=None):
        # attributes: {(locus, refining): [one exon's exonerate attributes, ...]}, else one plain exon
        # a_hits: more of A's models with a (weaker, 90% identity) hit, after A1's (#221)
        # fails: {(locus, refining): [exit code of each exonerate run, in turn, -11 a segfault]}; a run
        # past the list works (#418)
        self.a, self.calls, self.attributes = a, [], attributes or {}
        self.fails = {key: list(codes) for key, codes in (fails or {}).items()}
        self.span, self.strand, self.a_evalue, self.a_hits = span or SPAN, strand, a_evalue, a_hits

    def run(self, tool, *args, stdout=None, **kwargs):
        self.calls.append((tool,) + args)
        if tool == "tblastn":
            locus = os.path.basename(args[args.index("-query") + 1]).replace("_models.fasta", "")
            evalue = self.a_evalue if locus == "A" else "1e-30"
            text = "" if (locus == "A" and self.a == "no hit") else \
                "%s1\tg\t100.0\t10\t0\t0\t1\t10\t%d\t%d\t%s\t50\n" % ((locus,) + self.span[locus] + (evalue,))
            if locus == "A" and text:
                text += "".join("%s\tg\t90.0\t10\t1\t0\t1\t10\t%d\t%d\t1e-20\t40\n" % ((model,) + self.span["A"])
                                for model in self.a_hits)
        elif tool == "exonerate":
            with open("tempFasta.fasta") as fh:
                locus = fh.readline()[1:].strip()
            refining = "--refine" in args
            codes = self.fails.get((locus, refining))
            if codes:
                code = codes.pop(0)
                with open(stdout, "w") as fh:
                    fh.write("Command line: [exonerate ...]\n")   # what it wrote before it died
                raise toolrunner.ToolError(tool, (tool,) + args, code, "Segmentation fault" if code < 0 else "error")
            if locus == "A" and (self.a == "no alignment" or (self.a == "no refined alignment" and refining)):
                text = NO_ALIGNMENT
            else:
                start, end = self.span[locus]
                text = ALIGNMENT % {"locus": locus, "start0": start - 1, "start": start, "end": end,
                                    "strand": self.strand,
                                    "exons": exons(start, end, self.attributes.get((locus, refining)), self.strand)}
        else:
            return
        with open(stdout, "w") as fh:
            fh.write(text)


class AMissingGene(Batch):
    """#186: a locus that gives no alignment (no tblastn hit, or no exonerate alignment in the first
    pass or the refinement) is a missing gene: a warning, the locus skipped, the other loci annotated
    and the genome completed. No hit failed the genome (IndexError); no exonerate alignment hung it
    forever (`readline()` gives "" at the end of a file, never the None the guards waited for)."""

    def annotate(self, a, a_model_length=10, attributes=None, sequence=MISSING_GENOME, a_models=None, **tools):
        # a_models: A's other models in proteinDB, {id: length}, after A1 (#221)
        install = os.path.join(self.dir, "install") + "/"
        db = install + "src/scripts/annotation/proteinDB/"
        os.makedirs(db)
        for locus, length in (("A", a_model_length), ("B", 10)):
            with open(db + locus + "_models.fasta", "w") as fh:
                fh.write(">%s1\n%s\n" % (locus, "M" + "A" * (length - 1)))
                if locus == "A":
                    fh.write("".join(">%s\n%s\n" % (model, "M" + "A" * (n - 1)) for model, n in (a_models or {}).items()))
        os.chdir(self.scratch)
        genome = os.path.join(self.scratch, "g.fasta")
        with open(genome, "w") as fh:
            fh.write(">g\n%s\n" % sequence)
        ctx = batch.SampleContext("g.fasta")
        files = [open(name, "w") for name in ("gff", "warn", "cds", "log")]
        done, error = [], []

        def run():
            try:
                ap._gene_models(ctx, genome, [], "g.fasta", *files, CannedTools(a, attributes, **tools), install,
                                self.lines.append)
                done.append(True)
            except Exception as exc:
                error.append(exc)
        worker = threading.Thread(target=run, daemon=True)   # the hang never returns
        worker.start()
        worker.join(30)
        self.assertFalse(worker.is_alive(), "annotation hung on locus A")
        if error:
            raise error[0]
        for fh in files:
            fh.close()
        read = {}
        for name in ("gff", "warn", "cds", "log"):
            with open(name) as fh:
                read[name] = fh.read()
        self.assertWordedOneWay(read["warn"])
        return ctx, read

    def assertWordedOneWay(self, warnings):
        """#247: every fixture's warnings file, whatever the test checks: none of the old misspellings,
        no double space, no trailing whitespace."""
        for line in warnings.splitlines():
            for wrong in ("successfull", "dowstream", "upstrean", "imcoplete", "  "):
                self.assertNotIn(wrong, line, "warnings line %r" % line)
            self.assertEqual(line, line.rstrip(), "trailing whitespace: %r" % line)

    def assertMissingA(self, ctx, read):
        self.assertIn("Missing gene: locus A did not provide any alignment\n", read["warn"])
        self.assertIn("Missing gene: locus A did not provide any alignment", read["log"])
        self.assertIn("\tgene\t4\t36\t", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        self.assertNotIn("ID=A_", read["gff"])
        self.assertIn(">B", read["cds"])
        self.assertNotIn(">A", read["cds"])
        self.assertEqual(ctx.warnings, ["1 locus missing: A"])

    def test_both_loci_found(self):
        ctx, read = self.annotate("found")
        self.assertIn("ID=A_gene", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        self.assertEqual(ctx.warnings, [])

    def test_no_tblastn_hit(self):
        self.assertMissingA(*self.annotate("no hit"))

    def test_no_exonerate_alignment(self):
        self.assertMissingA(*self.annotate("no alignment"))

    def test_no_alignment_in_the_refinement(self):
        # A 50-residue model for a 10-codon gene: the first pass isn't valid, so A is refined.
        self.assertMissingA(*self.annotate("no refined alignment", a_model_length=50))

    def test_the_batch_summary_names_the_missing_loci(self):
        ctx = batch.SampleContext("g.fasta")
        ap._record_missing(ctx, ["UL128", "RL13"])
        self.assertEqual(ctx.warnings, ["2 loci missing: UL128, RL13"])
        ctx.logFile = None
        summary = batch.format_summary([batch.record_success(ctx)])
        self.assertIn("Completed with warnings:", summary)
        self.assertIn("g.fasta: 2 loci missing: UL128, RL13", summary)


# #212: A (no ATG at its start, 4..33, TAA after) is next to position 1, and the genome's last codon
# but one is ATG: the upstream start search, unbounded, wrapped round to it (Python's negative
# slices), giving A a start at -2. B is a plain gene at 43..72.
NEAR_START = "CCC" + "GCT" * 10 + "TAA" + "CCCCCC" + "ATG" + "GCT" * 9 + "TAA" + "C" * 30 + "ATG" + "CCC"
NEAR_START_SPAN = {"A": (4, 33), "B": (43, 72)}
# Both on the negative strand: B a plain gene at 7..36 (TTA, then its CAT, reversed), A (no ATG at its
# start, 100..129) ends 3 bases before the genome's end, so its upstream start search runs off the end.
NEAR_END = "CCC" + "TTA" + "AGC" * 9 + "CAT" + "C" * 60 + "TTA" + "AGC" * 10 + "CCC"
NEAR_END_SPAN = {"A": (100, 129), "B": (7, 36)}


class WeakHitsAndTheGenomesEdges(AMissingGene):
    """#212: a locus whose best tblastn hit has an e-value above 1e-10 is a missing gene (absent genes
    were annotated on noise); every codon search stops at the genome's edges, so no feature is written
    outside 1..genome length; and the GFF refuses one that would be."""

    def coordinates(self, gff):
        return [int(n) for line in gff.splitlines() for n in line.split("\t")[3:5]]

    def test_a_weak_hit_is_a_missing_gene(self):
        ctx, read = self.annotate("found", a_evalue="3.4")
        message = "Missing gene: locus A's best tblastn hit is too weak (e-value 3.4, above 1e-10)"
        self.assertIn(message + "\n", read["warn"])
        self.assertIn(message, read["log"])
        self.assertNotIn("ID=A_", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        self.assertEqual(ctx.warnings, ["1 locus missing: A"])

    def test_a_strong_hit_is_annotated(self):
        for evalue in ("1.7e-16", "1e-10"):
            with self.subTest(evalue=evalue):
                shutil.rmtree(self.scratch)
                os.makedirs(self.scratch)
                shutil.rmtree(os.path.join(self.dir, "install"), ignore_errors=True)
                ctx, read = self.annotate("found", a_evalue=evalue)
                self.assertIn("ID=A_gene", read["gff"])
                self.assertEqual(ctx.warnings, [])

    def test_the_best_hit_decides(self):
        path = os.path.join(self.dir, "hits.txt")
        with open(path, "w") as fh:
            fh.write("A1\tg\t100.0\t10\t0\t0\t1\t10\t4\t33\t3.4\t20\n"
                     "A2\tg\t90.0\t10\t0\t0\t1\t10\t4\t33\t2e-40\t90\n")
        self.assertEqual(ap._best_evalue(path), 2e-40)

    def test_a_start_search_stops_at_position_1(self):
        ctx, read = self.annotate("found", sequence=NEAR_START, span=NEAR_START_SPAN)
        self.assertIn("ID=A_gene", read["gff"])
        coordinates = self.coordinates(read["gff"])
        self.assertTrue(all(1 <= c <= len(NEAR_START) for c in coordinates), coordinates)
        self.assertIn("- Reached the genome's edge while searching for start codon upstream!\n"
                      "Start codon could not be found upstream\n", read["warn"])

    def test_a_start_search_stops_at_the_genomes_end(self):
        ctx, read = self.annotate("found", sequence=NEAR_END, span=NEAR_END_SPAN, strand="-")
        self.assertIn("ID=A_gene", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        coordinates = self.coordinates(read["gff"])
        self.assertTrue(all(1 <= c <= len(NEAR_END) for c in coordinates), coordinates)
        self.assertIn("- Reached the genome's edge while searching for start codon upstream!\n"
                      "Start codon could not be found upstream\n", read["warn"])

    def test_the_gff_refuses_a_feature_outside_the_genome(self):
        path = os.path.join(self.dir, "out.gff")
        with open(path, "w") as raw:
            gff = ap._CheckedGff(raw, 100)
            gff.write("g\texonerate\tgene\t1\t100\t.\t+\t.\tID=A_gene\n")
            for start, end in ((-2, 30), (0, 30), (5, 101)):
                with self.subTest(start=start, end=end), self.assertRaises(ValueError) as caught:
                    gff.write("g\texonerate\tgene\t%d\t%d\t.\t+\t.\tID=A_gene\n" % (start, end))
                self.assertIn("outside the genome (1..100)", str(caught.exception))
                self.assertIn("ID=A_gene", str(caught.exception))
        with open(path) as fh:
            self.assertEqual(fh.read(), "g\texonerate\tgene\t1\t100\t.\t+\t.\tID=A_gene\n")


def negative_strand_genome(gene, downstream):
    """#167: B a plain negative-strand gene at 7..36, then A on the negative strand: `gene` (its codons
    as read, not starting ATG), TAA, then `downstream` (read on, past A's stop), with a stop codon just
    before A's start, so its upstream search fails at once. Returns (genome, spans)."""
    read = gene + "TAA" + downstream            # A as its downstream start search reads it
    head = "CCC" + "TTA" + "AGC" * 9 + "CAT" + "CCC"
    a_end = len(head) + len(read)
    genome = head + reverse_complement(read) + "TTA" + "CCC"
    return genome, {"A": (a_end - len(gene) + 1, a_end), "B": (7, 36)}


def reverse_complement(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


class TheNegativeStrandsDownstreamStartSearch(AMissingGene):
    """#167: pass 1's negative-strand downstream start search now stops at the first stop codon, as the
    other three start searches do, and the locus goes to refinement like any failed search."""

    def test_a_stop_before_the_first_atg_stops_the_search(self):
        # Read downstream: GCT, TAA, GCT, then ATG. It used to scan past the stop and take that ATG,
        # three codons in (a "valid" ORF short of the reference protein's start).
        genome, span = negative_strand_genome("GCT" + "TAA" + "GCT" + "ATG" + "GCT" * 6, "GCT" * 25)
        ctx, read = self.annotate("found", sequence=genome, span=span, strand="-")
        self.assertNotIn("Valid start codon found downstream!", read["warn"])
        self.assertNotIn("A valid ORF has been found for gene A!", read["warn"])
        self.assertIn("- Found a stop codon while searching for start codon downstream!\n"
                      "Start codon could not be found downstream\n", read["warn"])
        self.assertIn("Gene A is a pseudogene!", read["warn"])   # after the refinement: that stop interrupts it
        self.assertIn("ID=A_gene", read["gff"])

    def test_a_window_with_no_atg_ending_on_a_stop_skips_nothing(self):
        # No ATG in the 29 codons read, and the last one is TGA: the stray check fired on it and the
        # locus returned True, so A was never written and every locus after it was skipped.
        genome, span = negative_strand_genome("GCT" * 10, "GCT" * 17 + "TGA" + "GCT" * 5)
        ctx, read = self.annotate("found", sequence=genome, span=span, strand="-")
        self.assertIn("ID=A_gene", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        self.assertIn("- Found a stop codon while searching for start codon downstream!\n"
                      "Start codon could not be found downstream\n", read["warn"])


def strand_genome(strand, a_read, a_length=30):
    """#216: B a plain gene, then A, both on `strand`; `a_read` is A as read from its start (its first
    `a_length` bases are the model's span), then on. The same reading on either strand."""
    if strand == "+":
        head = "CCC" + "ATG" + "GCT" * 9 + "TAA" + "CCC"
        return head + a_read + "CCC", {"A": (len(head) + 1, len(head) + a_length), "B": (4, 33)}
    head = "CCC" + "TTA" + "AGC" * 9 + "CAT" + "CCC"
    end = len(head) + len(a_read)
    return head + reverse_complement(a_read) + "CCC", {"A": (end - a_length + 1, end), "B": (7, 36)}


def mirrored_genome(strand, upstream, a_read, a_length=30, downstream_edge=False):
    """#251: B a plain gene, then A, both on `strand`, with A read the same on either strand from
    `upstream` (what lies before A's start, as read) through `a_read` (A from its start, then on).
    strand_genome isn't a mirror upstream of A: the positive strand meets the stop ending B's region,
    the negative the genome's edge. Here both strands' searches meet the same codons. With
    `downstream_edge` (#260), `a_read` ends at the genome's edge on either strand (B is placed before
    A as read, so the negative strand's genome starts with A's downstream end)."""
    if strand == "+":
        head = "CCC" + "ATG" + "GCT" * 9 + "TAA" + "CCC"
        start = len(head) + len(upstream) + 1
        tail = "" if downstream_edge else "CCC"
        return head + upstream + a_read + tail, {"A": (start, start + a_length - 1), "B": (4, 33)}
    head = "CCC" + "TTA" + "AGC" * 9 + "CAT" + "CCC"
    if downstream_edge:
        a = reverse_complement(upstream + a_read)   # A's downstream end at position 1
        end = len(a_read)
        return a + head, {"A": (end - a_length + 1, end), "B": (len(a) + 7, len(a) + 36)}
    end = len(head) + len(a_read)
    return head + reverse_complement(upstream + a_read) + "CCC", {"A": (end - a_length + 1, end), "B": (7, 36)}


# Upstream of A as read: three codons, then (read backwards, as the upstream search does) a stop.
UPSTREAM_STOP = "CCC" + "TAA" + "GCT" * 3


def block(warnings, locus):
    """A locus's block of the warnings file: from its name line to the next blank line."""
    lines = warnings.split("\n")
    start = lines.index(locus)
    return lines[start:lines.index("", start)]


class AlternativeStartCodons(AMissingGene):
    """#216: a table of known non-ATG starts (UL30A's ACG, per Merlin's GenBank record) replaces the RL6
    TTG special case, which never ran; such a gene is translated with Met first. The negative strand's
    always-true condition (`not ATG or not (TTG and RL6)`) searched every gene's start: now both
    strands search only when the start isn't one."""

    def setUp(self):
        super().setUp()
        table = dict(ap.ALTERNATIVE_STARTS) if hasattr(ap, "ALTERNATIVE_STARTS") else {}
        self.addCleanup(setattr, ap, "ALTERNATIVE_STARTS", table)

    def test_the_table(self):
        self.assertEqual(ap.ALTERNATIVE_STARTS, {"UL30A": "ACG"})
        self.assertTrue(ap.is_start("ATG", "UL1"))
        self.assertTrue(ap.is_start("ACG", "UL30A"))
        self.assertFalse(ap.is_start("ACG", "UL1"))
        self.assertFalse(ap.is_start("TTG", "RL6"))

    def test_an_alternative_start_is_translated_as_met(self):
        cds = "ACG" + "GCT" * 9 + "TAA"
        self.assertEqual(ap.translate_cds(cds, "UL30A"), "M" + "A" * 9 + "*")
        self.assertEqual(ap.translate_cds(cds, "UL1"), "T" + "A" * 9 + "*")
        self.assertEqual(ap.translate_cds("ATG" + "GCT" * 9 + "TAA", "UL30A"), "M" + "A" * 9 + "*")

    def test_the_proteins_file_has_met_first(self):
        os.chdir(self.scratch)
        with open("g_cds.fasta", "w") as fh:
            fh.write(">UL30A -\nACG%sTAA\n>UL1 +\nATG%sTAA\n" % ("GCT" * 9, "GCT" * 9))
        files = [open(name, "w") for name in ("gff", "warn", "cds", "proteins")]
        ap._proteins(batch.SampleContext("g.fasta"), "g", *files)
        with open("proteins") as fh:
            self.assertEqual(fh.read(), ">UL30A -\nM%s*\n>UL1 +\nM%s*\n" % ("A" * 9, "A" * 9))

    def test_a_model_missing_its_acg_finds_it_upstream(self):
        # As UL30A on Merlin: exonerate's model starts one codon in (it can't align M to ACG), so the
        # upstream search must take the ACG; with ATG only it ran on and the gene was an incomplete ORF.
        ap.ALTERNATIVE_STARTS["A"] = "ACG"
        genome, span = strand_genome("-", "ACG" + "GCT" * 9 + "TAA" + "GCT" * 30, a_length=30)
        span["A"] = (span["A"][0], span["A"][1] - 3)
        ctx, read = self.annotate("found", sequence=genome, span=span, strand="-")
        self.assertIn("Valid start codon found upstream!\n- Start codon refined 0 codons upstream\n", read["warn"])
        self.assertIn("A valid ORF has been found for gene A!", read["warn"])
        # The CDS runs from the stop codon to the ACG, 3 bases past the model's end.
        self.assertIn("\tCDS\t%d\t%d\t" % (span["A"][0] - 3, span["A"][1] + 3), read["gff"])

    def test_the_same_gene_under_another_name_is_incomplete(self):
        genome, span = strand_genome("-", "ACG" + "GCT" * 9 + "TAA" + "GCT" * 30, a_length=30)
        span["A"] = (span["A"][0], span["A"][1] - 3)
        ctx, read = self.annotate("found", sequence=genome, span=span, strand="-")
        self.assertNotIn("A valid ORF has been found for gene A!", read["warn"])

    def test_a_negative_strand_atg_gene_with_a_bad_stop_has_no_start_search(self):
        genome, span = strand_genome("-", "ATG" + "GCT" * 15 + "TAA" + "GCT" * 20)
        ctx, read = self.annotate("found", sequence=genome, span=span, strand="-")
        notes = block(read["warn"], "A")
        self.assertNotIn("- Looking for start codon upstream....", notes)
        self.assertIn("- Looking for stop codon downstream....", notes)
        self.assertIn("A valid ORF has been found for gene A!", notes)

    def test_both_strands_search_alike(self):
        found = {}
        for strand in "+-":
            shutil.rmtree(self.scratch)
            os.makedirs(self.scratch)
            shutil.rmtree(os.path.join(self.dir, "install"), ignore_errors=True)
            genome, span = strand_genome(strand, "ATG" + "GCT" * 15 + "TAA" + "GCT" * 20)
            ctx, read = self.annotate("found", sequence=genome, span=span, strand=strand)
            # Exactly: the negative strand's stop note said "codon(s)", the positive "codon" (#247).
            found[strand] = block(read["warn"], "A")
        self.assertEqual(found["+"], found["-"])


class ALongerPickedModel(AMissingGene):
    """#221: the length check compared a gene with the picked model only (the first tblastn hit above
    99.8% identity), so a correct gene was written as an incomplete ORF when that model was an outlier:
    RL5A (95 aa) against a 111-aa model, UL32 (1049 aa) against a 1294-aa one, on Merlin. A gene within
    10 aa of any model among the tblastn hits is complete; the picked model is unchanged."""

    def test_another_hit_model_of_the_genes_length_makes_it_complete(self):
        ctx, read = self.annotate("found", a_model_length=50, a_models={"A2": 10}, a_hits=("A2",))
        self.assertIn("A valid ORF has been found for gene A!", read["warn"])
        self.assertNotIn("gene A after prediction refinement", read["warn"])
        self.assertIn("\tCDS\t43\t75\t", read["gff"])   # the model, and its stop codon
        self.assertIn(">A +\nATG" + "GCT" * 9 + "TAA", read["cds"])

    def test_the_picked_model_is_still_the_one_aligned(self):
        tools = []
        original = CannedTools.run

        def run(self_, tool, *args, **kwargs):
            if tool == "exonerate":
                with open("tempFasta.fasta") as fh:
                    tools.append(fh.read())
            return original(self_, tool, *args, **kwargs)
        with mock.patch.object(CannedTools, "run", run):
            self.annotate("found", a_model_length=50, a_models={"A2": 10}, a_hits=("A2",))
        self.assertIn(">A\nM" + "A" * 49 + "\n", tools)

    def late_start(self, **models):
        # As RL5A on Merlin (negative strand): the model starts 6 codons before the ATG, so the start
        # moves 6 codons downstream, too many for pass 1 whatever the lengths; pass 2 decides.
        genome, span = strand_genome("-", "GCT" * 6 + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20, a_length=48)
        ctx, read = self.annotate("found", a_model_length=50, sequence=genome, span=span, strand="-", **models)
        self.assertIn("- Start codon refined 6 codons downstream\n", read["warn"])
        return span["A"], read

    def test_in_the_refinement_too(self):
        (start, end), read = self.late_start(a_models={"A2": 10}, a_hits=("A2",))
        self.assertIn("A valid ORF for gene A after prediction refinement!", read["warn"])
        self.assertIn("\tCDS\t%d\t%d\t.\t-\t" % (start - 3, end - 18), read["gff"])   # ATG to the stop

    def test_no_hit_model_within_10_aa_is_still_incomplete(self):
        ctx, read = self.annotate("found", a_model_length=50, a_models={"A2": 40}, a_hits=("A2",))
        self.assertIn("An incomplete ORF for gene A after prediction refinement!", read["warn"])
        self.assertIn("\tmisc_feature\t", read["gff"])

    def test_a_model_without_a_hit_doesnt_count(self):
        ctx, read = self.annotate("found", a_model_length=50, a_models={"A2": 10})
        self.assertIn("An incomplete ORF for gene A after prediction refinement!", read["warn"])

    def test_in_the_refinement_without_a_fitting_model_still_incomplete(self):
        (start, end), read = self.late_start(a_models={"A2": 40}, a_hits=("A2",))
        self.assertIn("An incomplete ORF for gene A after prediction refinement!", read["warn"])


class AnExonerateCrash(AMissingGene):
    """#418: exonerate segfaulted in the refinement of one locus, and the whole genome failed, its ~40
    loci already modelled. A failed exonerate run now costs the locus at most: a refinement that fails
    leaves the first pass's model, written as an incomplete gene; a first pass that fails, a missing gene.
    A crash (a signal) is retried once first; the batch summary names the loci that fell back."""

    def test_a_refinement_that_crashes_twice_leaves_the_first_pass_model(self):
        # A 50-residue model for a 10-codon gene: the first pass isn't valid, so A is refined.
        ctx, read = self.annotate("found", a_model_length=50, fails={("A", True): [-11, -11]})
        self.assertEqual(read["warn"], "A: exonerate's refinement crashed (signal 11); the first pass's model is "
                                       "written, as an incomplete gene\n\n"
                                       "A valid ORF has been found for gene B!\n\n")
        self.assertIn("\tmisc_feature\t43\t", read["gff"])   # the first pass's model
        self.assertIn("ID=B_gene", read["gff"])
        self.assertEqual(ctx.warnings, ["1 incomplete gene: A", "exonerate failed on 1 locus: A (see the warnings file)"])

    def test_the_first_pass_models_frameshifts_come_with_it(self):
        ctx, read = self.annotate("found", a_model_length=50, fails={("A", True): [-11, -11]},
                                  attributes={("A", False): ["insertions 0 ; deletions 0 ; frameshifts 2"]})
        self.assertIn("as an incomplete gene\nFrameshift in exon 43-72 (2 frameshifts, from exonerate)\n", read["warn"])
        self.assertIn("1 locus with frameshifts: A", ctx.warnings)

    def test_a_crash_the_retry_gets_past_is_only_in_the_log(self):
        crashed, read = self.annotate("found", a_model_length=50, fails={("A", True): [-11]})
        plain, unharmed = self.annotate_again("found", a_model_length=50)
        self.assertEqual(read["warn"], unharmed["warn"])   # the refinement's own model
        self.assertEqual(read["gff"], unharmed["gff"])
        self.assertEqual(crashed.warnings, plain.warnings)
        self.assertIn("Locus A: exonerate crashed (signal 11); retrying\n"
                      "Locus A: exonerate crashed (signal 11); retried, and the retry succeeded\n", read["log"])

    def test_an_ordinary_failure_isnt_retried(self):
        ctx, read = self.annotate("found", a_model_length=50, fails={("A", True): [1]})
        self.assertIn("A: exonerate's refinement failed (exit 1); the first pass's model is written, as an "
                      "incomplete gene\n", read["warn"])
        self.assertNotIn("retry", read["log"])
        self.assertIn("exonerate failed on 1 locus: A (see the warnings file)", ctx.warnings)

    def test_a_first_pass_that_crashes_twice_is_a_missing_gene(self):
        ctx, read = self.annotate("found", fails={("A", False): [-11, -11]})
        self.assertIn("Missing gene: locus A: exonerate crashed (signal 11)\n", read["warn"])
        self.assertIn("Missing gene: locus A: exonerate crashed (signal 11)", read["log"])
        self.assertNotIn("ID=A_", read["gff"])
        self.assertIn("ID=B_gene", read["gff"])
        self.assertEqual(ctx.warnings, ["1 locus missing: A", "exonerate failed on 1 locus: A (see the warnings file)"])

    def annotate_again(self, *args, **kwargs):
        """The same genome annotated again, in a fresh folder, with nothing failing."""
        self.setUp()
        return self.annotate(*args, **kwargs)


class ARealCrash(unittest.TestCase):
    """#418, through the real ToolRunner: an exonerate that segfaults (a stand-in that kills itself with
    SIGSEGV) is taken as a crash, retried once, and its failure reported, never raised."""

    def exonerate(self, crashes):
        inst = FakeInstall()
        self.addCleanup(inst.cleanup)
        count = os.path.join(inst.root, "runs")
        # Crashes on its first `crashes` runs, then writes an alignment.
        inst.tool(toolrunner.TOOLS["exonerate"][0], "exonerate",
                  'echo run >> %s; [ $(wc -l < %s) -le %d ] && kill -SEGV $$; echo aligned' % (count, count, crashes))
        out = os.path.join(inst.root, "outputExonerate")
        log = mock.Mock()
        how = ap._exonerate(toolrunner.ToolRunner(inst.dir), log, "UL70", ["q.fasta", "g.fasta"], out)
        return how, "".join(c.args[0] for c in log.write.call_args_list), out

    def test_a_crash_the_retry_gets_past(self):
        how, log, out = self.exonerate(crashes=1)
        self.assertIsNone(how)
        self.assertIn("Locus UL70: exonerate crashed (signal 11); retried, and the retry succeeded\n", log)
        with open(out) as fh:
            self.assertEqual(fh.read(), "aligned\n")

    def test_two_crashes_are_reported_not_raised(self):
        how, log, _ = self.exonerate(crashes=2)
        self.assertEqual(how, "crashed (signal 11)")
        self.assertTrue(log.endswith("Locus UL70: exonerate crashed (signal 11)\n"), log)


PLAIN = "insertions 0 ; deletions 0"


class ThePositiveStrandsSearches(AMissingGene):
    """#223: in the refinement, the positive strand's downstream start search read its codons with the
    slice's ends swapped (always ""), so it never found a start; and the positive strand's stop search
    (both passes) wrote the new end into the first exon, not the last."""

    def late_start(self, strand):
        # #221's late_start on either strand: the start moves 6 codons downstream, too many for pass 1.
        genome, span = strand_genome(strand, "GCT" * 6 + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20, a_length=48)
        ctx, read = self.annotate("found", a_model_length=10, sequence=genome, span=span, strand=strand)
        return span["A"], read

    def test_the_refinement_finds_a_start_downstream(self):
        (start, end), read = self.late_start("+")
        notes = block(read["warn"], "A")
        self.assertNotIn("- Reached the genome's edge while searching for start codon downstream!", notes)
        self.assertIn("A valid ORF for gene A after prediction refinement!", notes)
        self.assertIn("\tCDS\t%d\t%d\t.\t+\t" % (start + 18, end + 3), read["gff"])   # ATG to the stop

    def test_both_strands_refine_alike(self):
        # #251: the whole paragraph, both passes, on a mirrored fixture (strand_genome isn't one
        # upstream of A, so this compared only the downstream half of the refinement's start search).
        found = {}
        for strand in "+-":
            self.fresh()
            genome, span = mirrored_genome(strand, UPSTREAM_STOP, "GCT" * 6 + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20,
                                           a_length=48)
            ctx, read = self.annotate("found", a_model_length=10, sequence=genome, span=span, strand=strand)
            (start, end) = span["A"]
            notes = block(read["warn"], "A")
            refinement = notes[notes.index("The prediction was not successful! Now attempting a refinement...."):]
            downstream = refinement[refinement.index("- Looking for start codon downstream...."):]
            self.assertEqual(found.setdefault("notes", notes), notes, "the %s strand's paragraph" % strand)
            cds = [line.split("\t")[3:5] for line in read["gff"].splitlines() if "\tCDS\t" in line and "ID=A_" in line]
            # The CDS from the gene's own start: the positive strand counts from `start`, the negative
            # from `end` (mirrored), each 18 bases in at the ATG and 3 past the model at the stop.
            offsets = (int(cds[0][0]) - start, end - int(cds[0][1])) if strand == "+" else \
                (end - int(cds[0][1]), int(cds[0][0]) - start)
            found[strand] = (downstream[:3], offsets)
        self.assertEqual(found["+"][0], ["- Looking for start codon downstream....", "Valid start codon found downstream!",
                                         "- Start codon refined 6 codons downstream"])
        self.assertEqual(found["+"], found["-"])
        self.assertEqual(found["+"][1], (18, -3))

    def test_both_strands_fail_alike(self):
        # #251: no start either way (a stop upstream; A's own stop before any ATG downstream), in both
        # passes. The refinement's negative strand said "Start codon could not be found at this stage";
        # its positive strand said nothing (pass 1's said it on both).
        found = {}
        for strand in "+-":
            self.fresh()
            genome, span = mirrored_genome(strand, UPSTREAM_STOP, "GCT" * 10 + "TAA" + "GCT" * 20)
            ctx, read = self.annotate("found", sequence=genome, span=span, strand=strand)
            found[strand] = block(read["warn"], "A")
        self.assertEqual(found["+"], found["-"])
        self.assertEqual(found["+"].count("Start codon could not be found at this stage"), 2)   # one per pass

    def fresh(self):
        shutil.rmtree(self.scratch)
        os.makedirs(self.scratch)
        shutil.rmtree(os.path.join(self.dir, "install"), ignore_errors=True)

    def stop_past_the_model(self, exon_count, refinement):
        """A on the positive strand with its stop one codon past the model, in `exon_count` touching
        exons; decided in pass 1, or (`refinement`) in pass 2 after a 6-codon start move. Gives the
        model's span, the start's offset into it, A's GFF lines and its CDS record."""
        late = 18 if refinement else 0
        read = "GCT" * (late // 3) + "ATG" + "GCT" * 10 + "TAA" + "CCC"
        genome, span = strand_genome("+", read, a_length=late + 30)
        attributes = [PLAIN] * exon_count
        ctx, read = self.annotate("found", sequence=genome, span=span,
                                  attributes={("A", False): attributes, ("A", True): attributes})
        self.assertIn("A valid ORF for gene A after prediction refinement!" if refinement else
                      "A valid ORF has been found for gene A!", read["warn"])
        lines = {}
        for line in read["gff"].splitlines():
            fields = line.split("\t")
            if "ID=A_" in line:
                lines.setdefault(fields[2], []).append((int(fields[3]), int(fields[4])))
        cds = read["cds"].split(">A +\n")[1].split("\n")[0]
        return span["A"], late, lines, cds

    def test_a_stop_past_the_model_extends_the_last_exon(self):
        for exon_count in (1, 2):
            for refinement in (False, True):
                with self.subTest(exons=exon_count, refinement=refinement):
                    self.fresh()
                    (start, end), late, lines, cds = self.stop_past_the_model(exon_count, refinement)
                    first_end = start + (end - start + 1) // 2 - 1   # where the fixture cuts two exons
                    expected = [(start + late, end + 6)] if exon_count == 1 else \
                        [(start + late, first_end), (first_end + 1, end + 6)]   # the CDS lines carry the stop
                    self.assertEqual(sorted(lines["CDS"]), expected)
                    self.assertEqual(lines["gene"], [(start + late, end + 6)])   # the last exon's new end
                    self.assertEqual(cds, "ATG" + "GCT" * 10 + "TAA")   # both exons, with the stop (#324)


FRAMESHIFT = "insertions 0 ; deletions 0 ; frameshifts 1"


class AFrameshiftedModel(AMissingGene):
    """#190: exonerate's frameshift notes, collected for the model that's written, go in its locus's
    block of the warnings file, one line per exon, and the genome gets one batch-summary warning naming
    the loci. They were collected and never written. The GFF and CDS are unchanged."""

    def test_a_frameshift_in_a_written_first_pass_model(self):
        plain_ctx, plain = self.annotate("found")
        shutil.rmtree(self.scratch)
        os.makedirs(self.scratch)
        shutil.rmtree(os.path.join(self.dir, "install"))
        ctx, read = self.annotate("found", attributes={("B", False): [FRAMESHIFT]})
        self.assertIn("A valid ORF has been found for gene B!\n"
                      "Frameshift in exon 4-33 (1 frameshift, from exonerate)\n\n", read["warn"])
        self.assertEqual(read["warn"].count("Frameshift"), 1)
        self.assertEqual(ctx.warnings, ["1 locus with frameshifts: B"])
        self.assertEqual(read["gff"], plain["gff"])
        self.assertEqual(read["cds"], plain["cds"])

    def test_a_first_pass_frameshift_in_a_model_thrown_away_for_refinement(self):
        ctx, read = self.annotate("found", a_model_length=50, attributes={("A", False): [FRAMESHIFT]})
        self.assertIn("after prediction refinement", read["warn"])
        self.assertNotIn("Frameshift", read["warn"])
        self.assertEqual(ctx.warnings, ["1 incomplete gene: A"])

    def test_a_frameshift_in_the_refined_model(self):
        ctx, read = self.annotate("found", a_model_length=50,
                                  attributes={("A", True): ["insertions 0 ; deletions 0 ; frameshifts 2"]})
        self.assertIn("Frameshift in exon 43-72 (2 frameshifts, from exonerate)\n", read["warn"])
        self.assertEqual(ctx.warnings, ["1 incomplete gene: A", "1 locus with frameshifts: A"])

    def test_two_exons_with_frameshifts(self):
        ctx, read = self.annotate("found", attributes={("B", False): [FRAMESHIFT, FRAMESHIFT]})
        self.assertIn("Frameshift in exon 4-18 (1 frameshift, from exonerate)\n"
                      "Frameshift in exon 19-33 (1 frameshift, from exonerate)\n", read["warn"])
        self.assertEqual(ctx.warnings, ["1 locus with frameshifts: B"])

    def test_two_loci_with_frameshifts(self):
        ctx, read = self.annotate("found", attributes={("A", False): [FRAMESHIFT], ("B", False): [FRAMESHIFT]})
        self.assertEqual(len(ctx.warnings), 1)
        self.assertRegex(ctx.warnings[0], r"^2 loci with frameshifts: [AB], [AB]$")

    def test_a_missing_gene_and_a_frameshift_in_one_genome(self):
        ctx, read = self.annotate("no hit", attributes={("B", False): [FRAMESHIFT]})
        self.assertEqual(ctx.warnings, ["1 locus missing: A", "1 locus with frameshifts: B"])
        ctx.logFile = None
        summary = batch.format_summary([batch.record_success(ctx)])
        self.assertIn("g.fasta: 1 locus missing: A; 1 locus with frameshifts: B", summary)


class OneParagraphPerLocus(AMissingGene):
    """#246: everything the warnings file says about a locus is one paragraph, with one blank line after
    it and none before. The refinement's lines and the missing-gene message ended with no blank line,
    so the next locus's messages joined their paragraph, and which messages shared one depended on the
    order the loci ran in. Each test checks the whole file."""

    def test_a_refined_locus_then_a_valid_one(self):
        ctx, read = self.annotate("found", a_model_length=50)
        self.assertEqual(read["warn"], "An incomplete ORF for gene A after prediction refinement!\n\n"
                                       "A valid ORF has been found for gene B!\n\n")

    def test_a_missing_locus_then_a_valid_one(self):
        ctx, read = self.annotate("no hit")
        self.assertEqual(read["warn"], "Missing gene: locus A did not provide any alignment\n\n"
                                       "A valid ORF has been found for gene B!\n\n")

    def test_a_refined_locus_with_a_frameshift(self):
        ctx, read = self.annotate("found", a_model_length=50,
                                  attributes={("A", True): ["insertions 0 ; deletions 0 ; frameshifts 2"]})
        self.assertEqual(read["warn"], "An incomplete ORF for gene A after prediction refinement!\n"
                                       "Frameshift in exon 43-72 (2 frameshifts, from exonerate)\n\n"
                                       "A valid ORF has been found for gene B!\n\n")

    def test_a_locus_that_searches_for_its_codons(self):
        # #221's late start: both passes search, and the refinement finds the start 6 codons in. The
        # search notes begin with the locus's name, which had a blank line of its own before it.
        genome, span = strand_genome("+", "GCT" * 6 + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20, a_length=48)
        ctx, read = self.annotate("found", sequence=genome, span=span)
        self.assertEqual(read["warn"], "A\n"
                         "Either the start or the stop codon was not found. Searching nearby....\n"
                         "- Looking for start codon upstream....\n"
                         "- Found a stop codon while searching for start codon upstream!\n"
                         "Start codon could not be found upstream\n"
                         "- Looking for start codon downstream....\n"
                         "Valid start codon found downstream!\n"
                         "- Start codon refined 6 codons downstream\n"
                         "- Looking for stop codon downstream....\n"
                         "Valid stop codon found downstream!\n"
                         "- Stop codon refined 0 codons downstream\n"
                         "The prediction was not successful! Now attempting a refinement....\n"
                         "Either the start or the stop codon was not found. Searching nearby....\n"
                         "- Looking for start codon upstream....\n"
                         "- Found a stop codon while searching for start codon upstream!\n"
                         "Start codon could not be found upstream\n"
                         "- Looking for start codon downstream....\n"
                         "Valid start codon found downstream!\n"
                         "- Start codon refined 6 codons downstream\n"
                         "- Looking for stop codon downstream....\n"
                         "Valid stop codon found downstream!\n"
                         "- Stop codon refined 0 codons downstream\n"
                         "A valid ORF for gene A after prediction refinement!\n\n"
                         "A valid ORF has been found for gene B!\n\n")

    # A refined locus whose CDS then fails its check: an internal stop, no stop at the model's end (so
    # both passes search to the genome's edge), and a 50-residue model, so the first pass is refined.
    FAILED_CDS = "ATG" + "GCT" * 4 + "TAA" + "GCT" * 4 + "TAA" + "C" * 30
    REFINED_SEARCH = ("A\n"
                      "Either the start or the stop codon was not found. Searching nearby....\n"
                      "- Looking for stop codon downstream....\n"
                      "- Reached the genome's edge while searching for stop codon downstream!\n"
                      "The prediction was not successful! Now attempting a refinement....\n"
                      "Either the start or the stop codon was not found. Searching nearby....\n"
                      "- Looking for stop codon downstream....\n"
                      "- Reached the genome's edge while searching for stop codon downstream!\n")

    def test_a_refined_locus_whose_cds_fails_is_written_once(self):
        # Its block was written, then written again with the CDS check's line and a second wording of
        # the outcome ("An imcoplete ORF has been found ..."), a blank line between the two copies.
        genome, span = strand_genome("+", self.FAILED_CDS, a_length=33)
        ctx, read = self.annotate("found", a_model_length=50, sequence=genome, span=span)
        self.assertEqual(read["warn"], self.REFINED_SEARCH +
                         "Gene A is a pseudogene!\n"
                         "- The coding sequence is interrupted by an early stop codon: 5 aa, where the best-matching known "
                         "version (A1) has 50\n\n"
                         "A valid ORF has been found for gene B!\n\n")

    def test_a_refined_locus_whose_cds_fails_with_a_frameshift(self):
        genome, span = strand_genome("+", self.FAILED_CDS, a_length=33)
        ctx, read = self.annotate("found", a_model_length=50, sequence=genome, span=span,
                                  attributes={("A", True): [FRAMESHIFT]})
        self.assertEqual(read["warn"], self.REFINED_SEARCH +
                         "Gene A is a pseudogene!\n"
                         "- The coding sequence is interrupted by an early stop codon: 5 aa, where the best-matching known "
                         "version (A1) has 50\n"
                         "Frameshift in exon 40-72 (1 frameshift, from exonerate)\n\n"
                         "A valid ORF has been found for gene B!\n\n")
        self.assertEqual(ctx.warnings, ["1 pseudogene: A", "1 locus with frameshifts: A"])

    def test_a_refined_locus_that_didnt_search_whose_cds_fails(self):
        # The span ends at the stop, so neither pass searches. Only the outcome line was written, then the
        # block in full after it (the first pass's line, the outcome again as "An imcoplete ORF has been
        # found ...", the check's line). Now once, in order.
        genome, span = strand_genome("+", self.FAILED_CDS, a_length=30)
        ctx, read = self.annotate("found", a_model_length=50, sequence=genome, span=span)
        self.assertEqual(read["warn"], "The prediction was not successful! Now attempting a refinement....\n"
                                       "Gene A is a pseudogene!\n"
                                       "- The coding sequence is interrupted by an early stop codon: 5 aa, where the best-matching known "
                         "version (A1) has 50\n\n"
                                       "A valid ORF has been found for gene B!\n\n")


class OneWordingPerEvent(AMissingGene):
    """#247: each event in the warnings file is worded one way, in both passes and on both strands. The
    refined-codon lines said "codon", "codon(s)" or "codons" whatever the count ("1 codons", "6 codon")
    and the start's had a double space; now "1 codon", otherwise "N codons", with one space."""

    def fresh_run(self):
        shutil.rmtree(self.scratch, ignore_errors=True)
        os.makedirs(self.scratch)
        shutil.rmtree(os.path.join(self.dir, "install"), ignore_errors=True)

    def warnings_for(self, a_read, a_length):
        self.fresh_run()
        genome, span = strand_genome("+", a_read, a_length=a_length)
        ctx, read = self.annotate("found", sequence=genome, span=span)
        return read["warn"].splitlines()

    def test_a_stop_moved_1_or_6_codons(self):
        for k, words in ((1, "1 codon"), (6, "6 codons")):
            lines = self.warnings_for("ATG" + "GCT" * (9 + k) + "TAA" + "GCT" * 20, 30)
            self.assertIn("- Stop codon refined %s downstream" % words, lines)

    def test_a_start_moved_1_or_6_codons_then_the_stop_0(self):
        # A start search also searches for the stop, found where the model ends: 0 codons.
        for k, words in ((1, "1 codon"), (6, "6 codons")):
            lines = self.warnings_for("GCT" * k + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20, 3 * k + 30)
            self.assertIn("- Start codon refined %s downstream" % words, lines)
            self.assertIn("- Stop codon refined 0 codons downstream", lines)

    def test_both_passes_word_a_search_alike(self):
        # The late start: both passes search, and meet the same events (a stop upstream, a start 6
        # codons downstream, the stop where the model ends). Pass 2 said "dowstream", pass 1 had no "!"
        # after its stop.
        lines = self.warnings_for("GCT" * 6 + "ATG" + "GCT" * 9 + "TAA" + "GCT" * 20, 48)
        refining = next(i for i, line in enumerate(lines) if line.startswith("The prediction was not success"))
        first, second = lines[1:refining], lines[refining + 1:lines.index("", refining) - 1]
        self.assertEqual(first, second)
        self.assertEqual(second[-3:], ["- Looking for stop codon downstream....", "Valid stop codon found downstream!",
                                       "- Stop codon refined 0 codons downstream"])

    def test_both_passes_word_a_negative_strand_start_found_upstream_alike(self):
        # A negative-strand model one codon inside its ATG: both passes find it upstream (a 50-residue
        # model, so pass 1's gene is too short and it's refined). Pass 2 said "upstrean".
        self.fresh_run()
        genome, span = strand_genome("-", "ATG" + "GCT" * 9 + "TAA" + "GCT" * 30, a_length=30)
        span["A"] = (span["A"][0], span["A"][1] - 3)
        ctx, read = self.annotate("found", a_model_length=50, sequence=genome, span=span, strand="-")
        lines = block(read["warn"], "A")
        refining = next(i for i, line in enumerate(lines) if line.startswith("The prediction was not success"))
        self.assertEqual(lines[1:refining], lines[refining + 1:-1])
        self.assertIn("Valid start codon found upstream!", lines[refining + 1:])


class ASearchThatFindsNothing(AMissingGene):
    """#260: a codon search that ran to the end of its window (the model's length minus the gene's, plus
    30 codons) wrote nothing, so a paragraph said a search started and never how it ended; and pass 1's
    negative-strand stop search never set foundStopCodon to False, so a locus whose stop it didn't find
    (UL26 on merlinVar) was written as a valid ORF without a stop."""

    def paragraphs(self, upstream, a_read, a_length=30, a_model_length=10, downstream_edge=False):
        """A's paragraph and the GFF on each strand, from mirrored genomes."""
        found = {}
        for strand in "+-":
            shutil.rmtree(self.scratch, ignore_errors=True)
            os.makedirs(self.scratch)
            shutil.rmtree(os.path.join(self.dir, "install"), ignore_errors=True)
            genome, span = mirrored_genome(strand, upstream, a_read, a_length, downstream_edge)
            ctx, read = self.annotate("found", a_model_length=a_model_length, sequence=genome, span=span,
                                      strand=strand)
            found[strand] = (block(read["warn"], "A"), read["gff"])
        return found

    def assertNotValidInPass1(self, found):
        for strand, (lines, gff) in found.items():
            self.assertNotIn("A valid ORF has been found for gene A!", lines, "the %s strand" % strand)
            self.assertIn("The prediction was not successful! Now attempting a refinement....", lines,
                          "the %s strand" % strand)

    def test_a_stop_not_found_in_its_window_sends_the_locus_to_refinement(self):
        # A's ATG and 9 codons, then 60 codons with no stop: more than the 30-codon window.
        self.assertNotValidInPass1(self.paragraphs(UPSTREAM_STOP, "ATG" + "GCT" * 69))

    def test_each_search_that_runs_out_of_its_window_says_so(self):
        # No start or stop near A: 40 GCT codons before it, 100 from it. A 10-residue model and an 11-codon
        # gene (the model's 10 and the codon after it, where its stop would be): each search's window is
        # 10 - 11 + 30 = 29 codons, and all three run out, in both passes.
        found = self.paragraphs("GCT" * 40, "GCT" * 100)
        self.assertEqual(found["+"][0], found["-"][0])
        lines = found["+"][0]
        for wording in ("- No start codon within 29 codons upstream!", "Start codon could not be found upstream",
                        "- No start codon within 29 codons downstream!", "Start codon could not be found downstream",
                        "- No stop codon within 29 codons downstream!"):
            self.assertEqual(lines.count(wording), 2, wording)   # one per pass
        # Each line follows its search's start.
        up = lines.index("- Looking for start codon upstream....")
        self.assertEqual(lines[up + 1:up + 3], ["- No start codon within 29 codons upstream!",
                                                "Start codon could not be found upstream"])

    def test_a_gene_much_longer_than_its_model_searches_nothing_and_says_so(self):
        # A 10-residue model and a 43-codon gene (42 and the codon after): 10 - 43 + 30 < 0, an empty window.
        lines = self.paragraphs("GCT" * 40, "GCT" * 100, a_length=126)["+"][0]
        self.assertIn("- No start codon within 0 codons upstream!", lines)
        self.assertIn("- No start codon within 0 codons downstream!", lines)
        self.assertIn("- No stop codon within 0 codons downstream!", lines)

    def test_a_stop_search_at_the_genomes_edge_sends_the_locus_to_refinement(self):
        # A's ATG and 9 codons, then 5 more and the genome ends: inside the window.
        self.assertNotValidInPass1(self.paragraphs(UPSTREAM_STOP, "ATG" + "GCT" * 14, downstream_edge=True))


class TheGenomeIsUsedAsACopy(Batch):
    """#160: makeblastdb wrote its BLAST database beside the user's genome (failing every genome if that
    folder is read-only), once per locus. Every tool now gets a copy in the scratch folder's input/
    subfolder, and the database is built once per genome. With a fake installation whose tools record
    their arguments, and the loci replaced by a recorder (their work needs the real tools)."""

    LOCI = ("UL1_models.fasta", "UL2_models.fasta")

    def setUp(self):
        super().setUp()
        self.inst = FakeInstall()
        self.addCleanup(self.inst.cleanup)
        self.calls = os.path.join(self.dir, "calls.txt")
        record = 'echo "$(basename "$0") $*" >> %s' % self.calls
        for tool in ("makeblastdb", "tblastn", "exonerate"):   # in whichever env runs them (#199)
            self.inst.tool(toolrunner.TOOLS[tool][0], tool, record)
        # The lncRNA step (python3 lncRNA_annotation.py) writes its three outputs where it runs.
        self.inst.tool("condaApp", "python", record + "\ntouch lncRNA140875_lncrna_seqs.fasta lncRNA140875_lncrna_gff3.gff"
                       " lncRNA140875_lncrna_left_out.txt")
        db = os.path.join(self.inst.root, "src", "scripts", "annotation", "proteinDB")
        os.makedirs(db)
        for name in self.LOCI + ("lncRNAs.fasta",):
            open(os.path.join(db, name), "w").close()
        self.genome = os.path.join(self.genomes, "g.fasta")
        with open(self.genome, "w") as fh:
            fh.write(">g\nACGT\n")
        self.loci = []

        def locus(f, genomeName, *args):
            self.loci.append((f, genomeName, os.path.isfile(genomeName)))
        old = ap._annotate_locus
        ap._annotate_locus = locus
        self.addCleanup(setattr, ap, "_annotate_locus", old)

    def run_it(self):
        results = self.run_batch([self.genome], installation_directory=self.inst.dir)
        self.assertEqual([(r.name, r.ok) for r in results], [("g.fasta", True)], self.lines)
        with open(self.calls) as fh:
            return [line.split() for line in fh]

    def test_no_tool_gets_the_users_genome(self):
        calls = self.run_it()
        copy = os.path.join("input", "genome.fasta")
        self.assertEqual([c for c in calls if c[0] == "makeblastdb"], [["makeblastdb", "-dbtype", "nucl", "-in", copy]])
        lncrna = [c for c in calls if c[0] == "python"]
        self.assertEqual(len(lncrna), 1)
        self.assertEqual(lncrna[0][lncrna[0].index("-i") + 1], copy)
        self.assertEqual(sorted(self.loci), [(f, copy, True) for f in self.LOCI])   # tblastn -db, exonerate
        for c in calls:
            self.assertNotIn(self.genome, c)
        self.assertEqual(os.listdir(self.genomes), ["g.fasta"])

    def test_the_summarys_warnings_point_to_the_warnings_file(self):
        # #302: it pointed to the log, which explains none of them
        def locus(f, *args):
            args[-1][ap.PSEUDOGENE].append(f.replace("_models.fasta", ""))
        ap._annotate_locus = locus
        self.run_it()
        with open(os.path.join(self.batch_dir, batch.SUMMARY_NAME)) as fh:
            self.assertIn("  g.fasta: 2 pseudogenes: UL1, UL2 (see %s)\n"
                          % os.path.join(self.batch_dir, "g.fasta_annotationWarnings.txt"), fh.read())

    def test_the_outputs_are_named_after_the_users_file(self):
        self.run_it()
        self.assertEqual(sorted(n for n in os.listdir(self.batch_dir) if not n.endswith(("_logFile.txt", "_tools.log"))),
                         [batch.SUMMARY_NAME, "g.fasta_annotation.gff", "g.fasta_annotationWarnings.txt",
                          "g.fasta_cds.fasta", "g.fasta_proteins.fasta"])
        self.assertFalse(os.path.exists(os.path.join(self.scratch, "input")))   # the copy goes when the genome is done


class ReverseComplement(unittest.TestCase):
    """Moved unchanged from the window (#136 decision 2); today's behaviour, pinned."""

    def test_bases_are_complemented_and_reversed(self):
        self.assertEqual(ap.reverse_complement("AACGT"), "ACGTT")

    def test_lower_case_comes_back_upper_case(self):
        self.assertEqual(ap.reverse_complement("aacgt"), "ACGTT")

    def test_anything_else_becomes_n(self):
        self.assertEqual(ap.reverse_complement("ARN-y"), "NNNNT")

    def test_empty(self):
        self.assertEqual(ap.reverse_complement(""), "")


class CheckCds(unittest.TestCase):
    """Moved unchanged from the window (#136 decision 2); today's behaviour, pinned. (Nothing calls it.)"""

    def test_a_stop_codon_inside(self):
        self.assertEqual(ap.check_cds("ATGTAAAAATGA"), "Stop codon in CDS")

    def test_the_last_codon_isnt_checked(self):
        self.assertIsNone(ap.check_cds("ATGAAATAA"))

    def test_a_length_not_a_multiple_of_three(self):
        self.assertEqual(ap.check_cds("ATGAAAA"), "Not multiple of 3 coding sequence length")

    def test_a_stop_codon_wins_over_the_length(self):
        self.assertEqual(ap.check_cds("ATGTGAA"), "Stop codon in CDS")


if __name__ == "__main__":
    unittest.main()
