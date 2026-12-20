"""The one-command pipeline (src/scripts/utils/fullpipeline.py), #234.

A folder of FASTQ pairs runs through reads filtering, assembly, genotyping, annotation and SNP calling,
sample by sample. These tests use stand-in stages (no toolchain): what's tested is the runner's own
work, i.e. the checks made before anything runs, the order, the skips a failure causes, the run summary
written as it goes, the stage folders' summaries, run_settings.txt and the exit code. The real stages
run in tests/harness/smoke_pipeline.py.
"""

import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import batch  # noqa: E402
import fullpipeline as fp  # noqa: E402
import annotationpipeline  # noqa: E402
import assemblypipeline  # noqa: E402
import genotypingpipeline  # noqa: E402
import readsfilteringpipeline  # noqa: E402
import snpcallingpipeline  # noqa: E402

READ_1 = "@r1/1\nACGT\n+\nIIII\n"
READ_2 = "@r1/2\nACGT\n+\nIIII\n"


class Run(unittest.TestCase):
    """A reads folder, an output folder path (not made) and a stand-in host index."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)
        self.reads = os.path.join(self.dir, "reads")
        self.out = os.path.join(self.dir, "results")
        os.mkdir(self.reads)
        self.host = os.path.join(self.dir, "host", "GRCh38")
        os.mkdir(os.path.dirname(self.host))
        for suffix in (".1.bt2", ".rev.1.bt2"):
            open(self.host + suffix, "w").close()
        self.addCleanup(os.chdir, os.getcwd())

    def sample(self, name):
        for n, text in ((1, READ_1), (2, READ_2)):
            with open(os.path.join(self.reads, "%s_%d.fastq" % (name, n)), "w") as fh:
                fh.write(text)

    def settings(self, **overrides):
        values = dict(reads_dir=self.reads, out_dir=self.out, host_index=self.host,
                      installation_directory=REPO + "/")
        values.update(overrides)
        return fp.RunSettings(**values)


class TheInputsAreCheckedFirst(Run):

    def test_an_output_folder_with_something_in_it_is_refused(self):
        self.sample("a")
        os.mkdir(self.out)
        open(os.path.join(self.out, "old.txt"), "w").close()
        problems = fp.check_inputs(self.settings())
        self.assertEqual(problems, ["%s: not empty (a run never overwrites; choose a new folder)" % self.out])
        self.assertEqual(os.listdir(self.out), ["old.txt"])

    def test_an_output_folder_the_tools_cant_handle(self):   # #284
        self.sample("a")
        self.out = os.path.join(self.dir, "Smith & Jones")
        problems = fp.check_inputs(self.settings())
        self.assertEqual(len(problems), 1, problems)
        self.assertIn('The output folder\'s path contains a space and "&"', problems[0])
        self.assertTrue(problems[0].endswith(": " + os.path.realpath(self.out)), problems[0])

    def test_its_reported_with_the_other_problems_when_there_are_no_reads(self):
        self.out = os.path.join(self.dir, "my results")
        problems = fp.check_inputs(self.settings())
        self.assertEqual(len(problems), 2, problems)
        self.assertEqual(problems[0], "%s: no FASTQ pairs" % self.reads)
        self.assertIn("contains a space", problems[1])

    def test_a_reads_folder_called_anything_is_fine(self):
        reads = os.path.join(self.dir, "Smith & Jones (it's 2026); é")
        os.rename(self.reads, reads)
        self.reads = reads
        self.sample("a")
        self.assertEqual(fp.check_inputs(self.settings()), [])

    def test_a_sample_name_the_tools_cant_handle_names_the_users_read_file(self):
        self.sample("a&b")
        self.assertEqual(fp.check_inputs(self.settings()), [
            "%s/a&b_1.fastq: the name 'a&b' can't be a Project_name (it must not contain \"&\"): rename the read "
            "files" % self.reads])

    def test_an_empty_or_new_output_folder_is_fine(self):
        self.sample("a")
        self.assertEqual(fp.check_inputs(self.settings()), [])
        os.mkdir(self.out)
        self.assertEqual(fp.check_inputs(self.settings()), [])

    def test_a_missing_reads_folder(self):
        missing = os.path.join(self.dir, "nowhere")
        self.assertEqual(fp.check_inputs(self.settings(reads_dir=missing)),
                         ["%s: no such folder" % missing])

    def test_a_reads_folder_with_no_pairs(self):
        self.assertEqual(fp.check_inputs(self.settings()), ["%s: no FASTQ pairs" % self.reads])

    def test_pairing_problems_are_listed(self):
        self.sample("a")
        open(os.path.join(self.reads, "b_1.fastq"), "w").close()
        open(os.path.join(self.reads, "notes.fastq"), "w").close()
        problems = fp.check_inputs(self.settings())
        self.assertEqual(problems, [
            "%s/b_1.fastq: a read 1 with no read 2 (b_2.fastq)" % self.reads,
            "%s/notes.fastq: not a read 1 or read 2 name" % self.reads,
        ])

    def test_gzipped_reads_are_refused(self):
        self.sample("a")
        open(os.path.join(self.reads, "b_1.fastq.gz"), "w").close()
        self.assertEqual(fp.check_inputs(self.settings()),
                         ["%s/b_1.fastq.gz: gzipped (GRACy takes uncompressed reads: decompress first)" % self.reads])

    def test_other_files_in_the_reads_folder_are_ignored(self):
        self.sample("a")
        open(os.path.join(self.reads, "README.txt"), "w").close()
        os.mkdir(os.path.join(self.reads, "sub"))
        self.assertEqual(fp.check_inputs(self.settings()), [])

    def test_the_samples_are_the_pairs_in_order(self):
        self.sample("b")
        self.sample("a")
        self.assertEqual(fp.read_pairs(self.reads), [
            ("a", os.path.join(self.reads, "a_1.fastq"), os.path.join(self.reads, "a_2.fastq")),
            ("b", os.path.join(self.reads, "b_1.fastq"), os.path.join(self.reads, "b_2.fastq")),
        ])

    def test_a_host_index_that_isnt_there(self):
        self.sample("a")
        missing = os.path.join(self.dir, "host", "hg19")
        self.assertEqual(fp.check_inputs(self.settings(host_index=missing)),
                         ["%s: no bowtie2 index (needs %s.1.bt2 and %s.rev.1.bt2, or the .bt2l pair)"
                          % (missing, missing, missing)])

    def test_a_large_host_index(self):
        self.sample("a")
        large = os.path.join(self.dir, "host", "big")
        for suffix in (".1.bt2l", ".rev.1.bt2l"):
            open(large + suffix, "w").close()
        self.assertEqual(fp.check_inputs(self.settings(host_index=large)), [])

    def test_no_host_index_when_host_reads_are_kept(self):
        self.sample("a")
        self.assertEqual(fp.check_inputs(self.settings(host_index=None)), [])

    def test_a_genotyping_database_that_isnt_there(self):
        self.sample("a")
        missing = os.path.join(self.dir, "db.txt")
        self.assertEqual(fp.check_inputs(self.settings(genotyping_db=missing)),
                         ["%s: no such genotyping database" % missing])

    def test_the_default_genotyping_database_is_the_bundled_one(self):
        self.assertEqual(self.settings().genotyping_db_path(),
                         os.path.join(REPO, "src", "scripts", "genotyping", "kmerDB", "mainDB_seqs_filtered.txt"))

    def test_a_bad_assembly_template(self):
        self.sample("a")
        missing = os.path.join(self.dir, "my.conf")
        self.assertIn("template %s: no such file" % missing,
                      fp.check_inputs(self.settings(assembly_template=missing)))

    def test_adapters_with_other_than_acgt(self):
        self.sample("a")
        self.assertEqual(fp.check_inputs(self.settings(adapter1="AGATCGGAAGNC", adapter2="AGATCGGAAGAGC")),
                         ["One of the adapter contains non-canonical DNA bases"])

    def test_a_single_or_short_adapter(self):
        self.sample("a")   # a full run always trims (#288)
        for one, two, problem in (("AGATCGGAAGAGC", "", "Only one adapter was given"),
                                  ("", "AGATCGGAAGAGC", "Only one adapter was given"),
                                  ("AGATCGGAAGAGC", "AGATC", "An adapter is too short")):
            with self.subTest(adapter1=one, adapter2=two):
                self.assertEqual(fp.check_inputs(self.settings(adapter1=one, adapter2=two)), [problem])


class StandIn:
    """Stand-in stages: each records its call and returns what `outcomes` says for (sample, stage):
    "ok" (the default), "fail", "warn", "raise" (an unexpected exception) or "skip" (fp.Skip)."""

    def __init__(self, test, outcomes=None):
        self.test = test
        self.outcomes = outcomes or {}
        self.calls = []

    def stages(self):
        return {stage: self._stage(stage) for stage in fp.STAGES}

    def _stage(self, stage):
        def run(sample, settings, folder, scratch, log):
            self.calls.append((sample.name, stage))
            self.test.assertTrue(os.path.isdir(scratch))
            self.test.assertEqual(os.path.dirname(scratch), folder)
            self.test.assertEqual(folder, fp.stage_dir(settings, stage, sample.name))
            self.scratch = scratch
            outcome = self.outcomes.get((sample.name, stage), "ok")
            if outcome == "fail":
                return batch.SampleResult(sample.name, ok=False, stage="step x", reason="tool exited 1",
                                          marker=os.path.join(folder, sample.name + "_FAILED"))
            if outcome == "raise":
                raise RuntimeError("a bug")
            if outcome == "skip":
                raise fp.Skip("no genome delivered")
            warnings = ["check this", "and this"] if outcome == "warn" else []
            return batch.SampleResult(sample.name, ok=True, warnings=warnings)
        return run


class RunAll(Run):

    def run_all(self, outcomes=None, **overrides):
        self.stand_in = StandIn(self, outcomes)
        self.logged = []
        self.result = fp.run_all(self.settings(**overrides), log=self.logged.append,
                                 stages=self.stand_in.stages(), command_line="run_pipeline.py --reads x")
        return self.result

    def summary(self):
        with open(os.path.join(self.out, "run_summary.tsv")) as fh:
            return [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#")]

    def test_each_sample_goes_through_every_stage_before_the_next(self):
        self.sample("b")
        self.sample("a")
        result = self.run_all()
        self.assertEqual(self.stand_in.calls, [(name, stage) for name in "ab" for stage in fp.STAGES])
        self.assertEqual(result.exit_code, 0)
        self.assertEqual(self.summary(), [["sample", "stage", "result"]]
                         + [[name, stage, "ok"] for name in "ab" for stage in fp.STAGES])

    def test_a_problem_with_the_inputs_runs_and_writes_nothing(self):
        result = self.run_all()
        self.assertEqual(result.problems, ["%s: no FASTQ pairs" % self.reads])
        self.assertEqual(result.exit_code, 1)
        self.assertEqual(self.stand_in.calls, [])
        self.assertFalse(os.path.exists(self.out))

    def test_a_failed_filtering_skips_the_samples_other_stages(self):
        self.sample("a")
        self.sample("b")
        result = self.run_all({("a", fp.FILTERING): "fail"})
        self.assertEqual(self.stand_in.calls, [("a", fp.FILTERING)] + [("b", stage) for stage in fp.STAGES])
        rows = self.summary()
        self.assertEqual(rows[1:6], [
            ["a", fp.FILTERING, "FAILED (tool exited 1 in step x)"],
            ["a", fp.ASSEMBLY, "skipped (reads filtering FAILED)"],
            ["a", fp.GENOTYPING, "skipped (reads filtering FAILED)"],
            ["a", fp.ANNOTATION, "skipped (reads filtering FAILED)"],
            ["a", fp.SNP_CALLING, "skipped (reads filtering FAILED)"],
        ])
        self.assertEqual(result.exit_code, 1)

    def test_a_failed_assembly_still_genotypes(self):
        self.sample("a")
        self.run_all({("a", fp.ASSEMBLY): "fail"})
        self.assertEqual(self.stand_in.calls, [("a", fp.FILTERING), ("a", fp.ASSEMBLY), ("a", fp.GENOTYPING)])
        self.assertEqual([row[2] for row in self.summary()[1:]], [
            "ok", "FAILED (tool exited 1 in step x)", "ok",
            "skipped (assembly FAILED)", "skipped (assembly FAILED)"])

    def test_a_failed_annotation_skips_snp_calling(self):
        self.sample("a")
        self.run_all({("a", fp.ANNOTATION): "fail"})
        self.assertEqual(self.summary()[-1], ["a", fp.SNP_CALLING, "skipped (annotation FAILED)"])

    def test_a_failed_genotyping_skips_nothing(self):
        self.sample("a")
        result = self.run_all({("a", fp.GENOTYPING): "fail"})
        self.assertEqual(len(self.stand_in.calls), 5)
        self.assertEqual(result.exit_code, 1)

    def test_warnings_are_listed_and_still_exit_0(self):
        self.sample("a")
        result = self.run_all({("a", fp.ANNOTATION): "warn"})
        self.assertEqual(self.summary()[4], ["a", fp.ANNOTATION, "warnings (check this; and this)"])
        self.assertEqual(result.exit_code, 0)

    def test_a_stage_that_raises_fails_that_sample_only(self):
        self.sample("a")
        self.sample("b")
        result = self.run_all({("a", fp.ASSEMBLY): "raise"})
        self.assertEqual(self.summary()[2], ["a", fp.ASSEMBLY, "FAILED (RuntimeError: a bug)"])
        self.assertEqual(self.stand_in.calls[-5:], [("b", stage) for stage in fp.STAGES])
        self.assertEqual(result.exit_code, 1)

    def test_a_stage_with_nothing_to_work_on_is_skipped(self):
        self.sample("a")
        result = self.run_all({("a", fp.ANNOTATION): "skip"})
        self.assertEqual(self.summary()[4:], [["a", fp.ANNOTATION, "skipped (no genome delivered)"],
                                              ["a", fp.SNP_CALLING, "skipped (annotation skipped)"]])
        self.assertEqual(result.exit_code, 1)

    def test_the_run_summary_gains_a_row_as_each_stage_finishes(self):
        self.sample("a")
        seen = []
        stand_in = StandIn(self)
        stages = stand_in.stages()
        genotype = stages[fp.GENOTYPING]

        def genotyping(sample, *args):
            seen.extend(self.summary())
            return genotype(sample, *args)
        stages[fp.GENOTYPING] = genotyping
        fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        self.assertEqual(seen, [["sample", "stage", "result"], ["a", fp.FILTERING, "ok"], ["a", fp.ASSEMBLY, "ok"]])

    def test_the_run_summary_says_whether_host_reads_were_removed(self):
        self.sample("a")
        self.run_all()
        with open(os.path.join(self.out, "run_summary.tsv")) as fh:
            self.assertEqual(fh.readline(), "# host reads removed: yes (bowtie2 index %s)\n" % self.host)
        shutil.rmtree(self.out)
        self.run_all(host_index=None)
        with open(os.path.join(self.out, "run_summary.tsv")) as fh:
            self.assertEqual(fh.readline(), "# host reads removed: no (--no-host-removal)\n")

    def test_each_stage_folder_gets_its_batch_summary(self):
        self.sample("a")
        self.sample("b")
        self.run_all({("a", fp.ASSEMBLY): "fail"})
        for stage in (fp.FILTERING, fp.ASSEMBLY, fp.GENOTYPING, fp.ANNOTATION):
            with open(os.path.join(fp.stage_dir(self.settings(), stage), "batch_summary.txt")) as fh:
                first = fh.readline()
            ran = 1 if stage == fp.ANNOTATION else 2
            done = 1 if stage == fp.ASSEMBLY else ran
            self.assertEqual(first, "%d of %d samples completed.\n" % (done, ran), stage)

    def test_snp_calling_has_a_folder_per_sample(self):
        self.sample("a")
        self.sample("b")
        self.run_all()
        for name in "ab":
            folder = os.path.join(self.out, "5_snpCalling", name)
            self.assertEqual(fp.stage_dir(self.settings(), fp.SNP_CALLING, name), folder)
            with open(os.path.join(folder, "batch_summary.txt")) as fh:
                self.assertEqual(fh.readline(), "1 of 1 samples completed.\n")

    def test_the_scratch_folders_are_removed(self):
        self.sample("a")
        self.run_all()
        self.assertFalse(os.path.exists(self.stand_in.scratch))
        leftovers = [name for _, dirs, _ in os.walk(self.out) for name in dirs if name.startswith(".scratch")]
        self.assertEqual(leftovers, [])

    def test_run_settings_records_the_values_commit_locks_and_command_line(self):
        self.sample("a")
        self.run_all(threads=4)
        with open(os.path.join(self.out, "run_settings.txt")) as fh:
            text = fh.read()
        self.assertIn("command line: run_pipeline.py --reads x\n", text)
        self.assertIn("threads: 4\n", text)
        self.assertIn("genotyping: minimum reads 10, minimum genotype share 0.01\n", text)
        self.assertIn("host_index: %s\n" % self.host, text)
        self.assertIn("genotyping database: %s\n" % self.settings().genotyping_db_path(), text)
        self.assertRegex(text, r"GRACy commit: [0-9a-f]{40}")
        for env in ("app", "current", "tools", "spades", "lofreq", "legacy"):
            with open(os.path.join(REPO, "envs", env + ".lock")) as fh:
                lock = fh.read()
            self.assertIn("--- envs/%s.lock ---\n%s" % (env, lock), text)

    def test_run_settings_records_poly_g_trimming(self):
        # #417: the value used, and the reads filtering line says what it means.
        self.sample("a")
        self.run_all(poly_g="on")
        with open(os.path.join(self.out, "run_settings.txt")) as fh:
            text = fh.read()
        self.assertIn("poly_g: on\n", text)
        self.assertIn("reads filtering: host removal on, trimming (poly-G tails: on for every sample), "
                      "deduplication and Merlin alignment on, recoding off\n", text)

    def test_poly_g_auto_is_described_as_decided_per_sample(self):
        self.sample("a")
        self.run_all()
        with open(os.path.join(self.out, "run_settings.txt")) as fh:
            self.assertIn("trimming (poly-G tails: decided per sample, see each sample's log), ", fh.read())

    def test_the_log_says_where_each_sample_is(self):
        self.sample("a")
        self.run_all()
        self.assertIn("\n=== a: assembly ===", self.logged)

    def test_its_own_messages_are_lines_like_the_modules(self):
        # #399: one line per call, as the windows and run_pipeline print them; a trailing "\n" would be a blank line.
        self.sample("a")
        self.sample("b")
        self.run_all({("a", fp.ASSEMBLY): "raise"})
        own = [text for text in self.logged if "===" in text or "raised:" in text or "Run summary" in text]
        self.assertEqual(sum("raised:" in text for text in own), 1)
        self.assertEqual(sum("Run summary" in text for text in own), 1)
        self.assertEqual([text for text in own if text.endswith("\n")], [])


class RelativePaths(Run):
    """#354: path settings given relative to the working folder still reach every stage, though each
    stage works in a folder of its own."""

    def setUp(self):
        super().setUp()
        self.db = os.path.join(self.dir, "db.txt")
        open(self.db, "w").close()
        self.template = os.path.join(self.dir, "template.conf")
        shutil.copy(fp.assemblyconf.DEFAULT_TEMPLATE, self.template)
        self.opened = []

    def relative(self):
        """Every path setting relative to self.dir, where the run starts."""
        os.chdir(self.dir)
        return self.settings(reads_dir="reads", out_dir="results", host_index=os.path.join("host", "GRCh38"),
                             genotyping_db="db.txt", assembly_template="template.conf")

    def stages(self):
        """Each opens what it uses from its scratch folder, as the real stages do."""
        def stage(uses):
            def run(sample, settings, folder, scratch, log):
                os.chdir(scratch)
                for path in uses(sample, settings):
                    with open(path):
                        self.opened.append(path)
                return batch.SampleResult(sample.name, ok=True)
            return run
        return {fp.FILTERING: stage(lambda sample, s: [sample.read1, sample.read2, s.host_index + ".1.bt2"]),
                fp.ASSEMBLY: stage(lambda sample, s: [s.assembly_template]),
                fp.GENOTYPING: stage(lambda sample, s: [s.genotyping_db_path()]),
                fp.ANNOTATION: stage(lambda sample, s: []), fp.SNP_CALLING: stage(lambda sample, s: [])}

    def test_every_stage_gets_full_paths(self):
        self.sample("a")
        result = fp.run_all(self.relative(), log=lambda text: None, stages=self.stages(), command_line="x")
        self.assertEqual(result.rows, [("a", stage, "ok") for stage in fp.STAGES])
        self.assertEqual(self.opened, [os.path.join(self.reads, "a_1.fastq"), os.path.join(self.reads, "a_2.fastq"),
                                       self.host + ".1.bt2", self.template, self.db])

    def test_run_settings_records_full_paths(self):
        self.sample("a")
        fp.run_all(self.relative(), log=lambda text: None, stages=self.stages(), command_line="x")
        with open(os.path.join(self.out, "run_settings.txt")) as fh:
            text = fh.read()
        for line in ("reads_dir: %s\n" % self.reads, "host_index: %s\n" % self.host,
                     "genotyping_db: %s\n" % self.db, "assembly_template: %s\n" % self.template,
                     "out_dir: %s\n" % self.out):
            self.assertIn(line, text)


class TheRealStages(Run):
    """Each real stage hands its pipeline's `_one` the settings a full run uses (decided on #234) and
    passes what it made to the next stage. The pipelines are patched: they run in the smoke harness."""

    def setUp(self):
        super().setUp()
        self.sample("a")
        self.sample_ = fp.Sample("a", os.path.join(self.reads, "a_1.fastq"), os.path.join(self.reads, "a_2.fastq"))
        self.scratch = os.path.join(self.dir, "scratch")
        os.mkdir(self.scratch)
        self.calls = []

    def call(self, stage, settings=None, ok=True, genome=None):
        settings = settings or self.settings()
        folder = fp.stage_dir(settings, stage, self.sample_.name)
        os.makedirs(folder, exist_ok=True)
        self.folder = folder
        return fp.STAGE_FUNCTIONS[stage](self.sample_, settings, folder, self.scratch, lambda text: None)

    def one(self, ok=True, genome=None, before=None):
        def run(*args, **kwargs):
            self.calls.append((args, kwargs))
            if before:
                before(*args)
            return batch.SampleResult("a", ok=ok, stage=None if ok else "x", reason=None if ok else "boom",
                                      genome=genome)
        return run

    def test_reads_filtering(self):
        def fill(pair, codes, settings, log, statistics):
            statistics[pair] = ["10", "9"]
        with mock.patch.object(readsfilteringpipeline, "filter_one", self.one(before=fill)):
            result = self.call(fp.FILTERING)
        self.assertTrue(result.ok)
        (pair, codes, settings, _, _), _ = self.calls[0]
        self.assertEqual(pair, (self.sample_.read1, self.sample_.read2))
        self.assertEqual(codes, {"a_1.fastq": "a_1.fastq", "a_2.fastq": "a_2.fastq"})
        self.assertEqual(settings, readsfilteringpipeline.RunSettings(
            threads=8, batch_dir=self.folder, host_removal=True, name_recoding=False, trimming=True,
            deduplication=True, merlin_alignment=True, installation_directory=REPO + "/",
            scratch_dir=self.scratch, adapter1="", adapter2="", bowtie_index=self.host + ".rev.1.bt2"))
        base = os.path.join(self.folder, "a_nh_tr")
        self.assertEqual(self.sample_.filtered, (base + "_1.fastq", base + "_2.fastq"))
        self.assertEqual(self.sample_.deduplicated, (base + "_dd_1.fastq", base + "_dd_2.fastq"))
        self.assertEqual(self.sample_.statistics, ["10", "9"])

    def test_reads_filtering_takes_the_poly_g_setting(self):
        # #417: passed through as the adapters are; reads filtering decides with it.
        with mock.patch.object(readsfilteringpipeline, "filter_one", self.one()):
            self.call(fp.FILTERING, self.settings(poly_g="off"))
        self.assertEqual(self.calls[0][0][2].poly_g, "off")

    def test_reads_filtering_without_host_removal(self):
        with mock.patch.object(readsfilteringpipeline, "filter_one", self.one()):
            self.call(fp.FILTERING, self.settings(host_index=None, adapter1="ACGT"))
        settings = self.calls[0][0][2]
        self.assertFalse(settings.host_removal)
        self.assertEqual((settings.bowtie_index, settings.adapter1), ("", "ACGT"))
        self.assertEqual(self.sample_.filtered[0], os.path.join(self.folder, "a_tr_1.fastq"))

    def test_a_failed_filtering_passes_nothing_on(self):
        with mock.patch.object(readsfilteringpipeline, "filter_one", self.one(ok=False)):
            result = self.call(fp.FILTERING)
        self.assertFalse(result.ok)
        self.assertIsNone(self.sample_.filtered)
        self.assertIsNone(self.sample_.statistics)

    def filtered(self):
        folder = fp.stage_dir(self.settings(), fp.FILTERING)
        os.makedirs(folder)
        names = {}
        for key, code in (("filtered", "_nh_tr"), ("deduplicated", "_nh_tr_dd")):
            pair = tuple(os.path.join(folder, "a%s_%d.fastq" % (code, n)) for n in (1, 2))
            for path in pair:
                open(path, "w").close()
            setattr(self.sample_, key, pair)
            names[key] = pair
        return names

    def test_assembly_writes_the_samples_conf_and_assembles_it(self):
        names = self.filtered()
        genome = os.path.join(self.dir, "a_genome.fasta")
        with mock.patch.object(assemblypipeline, "assemble_one", self.one(genome=genome)):
            result = self.call(fp.ASSEMBLY, self.settings(threads=4, memory_gb=32))
        self.assertTrue(result.ok)
        (config, settings, _), _ = self.calls[0]
        self.assertEqual(config.source_path, os.path.join(self.folder, "a.conf"))
        self.assertEqual(config.project_name, "a")
        self.assertEqual((config.read1, config.read2), names["deduplicated"])
        self.assertEqual((config.read1_to_fill, config.read2_to_fill), names["filtered"])
        self.assertEqual(settings, assemblypipeline.RunSettings(
            threads=4, memory_gb=32, keep_intermediate=False, installation_directory=REPO + "/",
            batch_dir=self.folder))
        self.assertEqual(self.sample_.genome, genome)

    def test_an_assembly_that_delivers_no_genome_passes_none_on(self):
        self.filtered()
        with mock.patch.object(assemblypipeline, "assemble_one", self.one()):
            self.call(fp.ASSEMBLY)
        self.assertIsNone(self.sample_.genome)

    def test_assembly_with_a_conf_that_cant_be_made(self):
        self.filtered()
        os.makedirs(fp.stage_dir(self.settings(), fp.ASSEMBLY))
        open(os.path.join(fp.stage_dir(self.settings(), fp.ASSEMBLY), "a.conf"), "w").close()
        with mock.patch.object(assemblypipeline, "assemble_one", self.one()):
            result = self.call(fp.ASSEMBLY)
        self.assertFalse(result.ok)
        self.assertEqual(result.stage, "making its conf")
        self.assertIn("already exists", result.reason)
        self.assertEqual(self.calls, [])

    def test_genotyping_takes_the_reads_before_deduplication(self):
        names = self.filtered()
        db = os.path.join(self.dir, "db.txt")
        open(db, "w").close()
        with mock.patch.object(genotypingpipeline, "genotype_one", self.one()):
            self.call(fp.GENOTYPING, self.settings(threads=2, genotyping_db=db))
        (pair, settings, _), _ = self.calls[0]
        self.assertEqual(pair, names["filtered"])
        self.assertEqual(settings, genotypingpipeline.RunSettings(
            batch_dir=self.folder, db_file=db, min_reads=10, min_share=0.01, threads=2,
            installation_directory=REPO + "/", scratch_dir=self.scratch))

    def test_annotation_annotates_the_genome(self):
        self.sample_.genome = os.path.join(self.dir, "2_assembly", "a_genome.fasta")
        with mock.patch.object(annotationpipeline, "annotate_one", self.one()):
            self.call(fp.ANNOTATION)
        (genome, settings, _), _ = self.calls[0]
        self.assertEqual(genome, self.sample_.genome)
        self.assertEqual(settings, annotationpipeline.RunSettings(
            batch_dir=self.folder, installation_directory=REPO + "/", scratch_dir=self.scratch))
        base = os.path.join(self.folder, "a_genome.fasta")
        self.assertEqual((self.sample_.gff, self.sample_.cds), (base + "_annotation.gff", base + "_cds.fasta"))

    def test_annotation_with_no_genome_is_skipped(self):
        with mock.patch.object(annotationpipeline, "annotate_one", self.one()):
            with self.assertRaisesRegex(fp.Skip, "^assembly delivered no genome$"):
                self.call(fp.ANNOTATION)
        self.assertEqual(self.calls, [])

    def test_a_failed_annotation_passes_nothing_on(self):
        self.sample_.genome = os.path.join(self.dir, "a_genome.fasta")
        with mock.patch.object(annotationpipeline, "annotate_one", self.one(ok=False)):
            self.call(fp.ANNOTATION)
        self.assertIsNone(self.sample_.gff)

    def test_snp_calling_uses_the_samples_own_genome_and_annotation(self):
        names = self.filtered()
        self.sample_.genome, self.sample_.gff, self.sample_.cds = "g.fasta", "g.gff", "g_cds.fasta"
        with mock.patch.object(snpcallingpipeline, "call_snps_one", self.one()):
            self.call(fp.SNP_CALLING, self.settings(threads=3))
        (pair, settings, _), _ = self.calls[0]
        self.assertEqual(pair, names["filtered"])
        self.assertEqual(self.folder, os.path.join(self.out, "5_snpCalling", "a"))
        self.assertEqual(settings, snpcallingpipeline.RunSettings(
            threads=3, base_quality=30, deduplication=True, reference_fasta="g.fasta", annotation_gff="g.gff",
            cds_fasta="g_cds.fasta", batch_dir=self.folder, installation_directory=REPO + "/",
            scratch_dir=self.scratch))

    def test_the_summary_table_of_reads_filtering(self):
        self.sample("b")
        stages = dict(fp.STAGE_FUNCTIONS)

        def filtering(sample, settings, folder, scratch, log):
            sample.statistics = ["100", "90"] if sample.name == "a" else None
            return batch.SampleResult(sample.name, ok=sample.name == "a", stage="x", reason="boom")
        stages[fp.FILTERING] = filtering
        for stage in fp.STAGES[1:]:
            stages[stage] = lambda sample, *args: batch.SampleResult(sample.name, ok=True)
        with mock.patch.object(readsfilteringpipeline, "_statistics_rows", lambda settings: (["Original", "Kept"], [])):
            fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        with open(os.path.join(self.out, "1_readsFiltering", "summaryTable.txt")) as fh:
            self.assertEqual(fh.read(), "Statistics\ta\t\nOriginal\t100\t\nKept\t90\t\n")


if __name__ == "__main__":
    unittest.main()
