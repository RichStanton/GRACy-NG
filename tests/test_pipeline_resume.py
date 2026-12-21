"""Resuming the one-command pipeline (src/scripts/utils/fullpipeline.py with resume=True, runrecord.py),
#236 / ADR-0011.

Stand-in stages that write the files the real ones do (no toolchain). A kill is a BaseException raised
from inside a stage, which the runner must not catch. A real SIGKILL, with the real stages, is
tests/harness/smoke_pipeline.py --resume.
"""

import errno
import json
import os
import shutil
import sys
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
sys.path.insert(0, os.path.join(REPO, "tests"))

import batch  # noqa: E402
import fullpipeline as fp  # noqa: E402
import readsfilteringpipeline  # noqa: E402
import test_fullpipeline  # noqa: E402

F, A, G, N, S = fp.FILTERING, fp.ASSEMBLY, fp.GENOTYPING, fp.ANNOTATION, fp.SNP_CALLING


class Killed(BaseException):
    """Stands for SIGKILL: nothing in the runner may handle it."""


class Stages:
    """Stand-in stages. `outcomes` maps (sample, stage) to "ok" (default), "warn", "fail", "none" (no HCMV
    reads, filtering only), "kill before" (as it starts) or "kill after" (its files written, not yet
    recorded). Each stage refuses to run over an earlier attempt's files, and to run without its inputs."""

    def __init__(self, outcomes=None, mark=""):
        self.outcomes = dict(outcomes or {})
        self.calls = []
        self.mark = mark   # put in the files, to tell one run's from another's

    def stages(self):
        return {stage: self._stage(stage) for stage in fp.STAGES}

    def _write(self, *paths):
        for path in paths:
            if os.path.exists(path):
                raise AssertionError("%s: left from an earlier attempt" % path)
            with open(path, "w") as fh:
                fh.write("%s%s\n" % (os.path.basename(path), self.mark))

    def _stage(self, stage):
        def run(sample, settings, folder, scratch, log):
            self.calls.append((sample.name, stage))
            outcome = self.outcomes.get((sample.name, stage), "ok")
            if outcome == "kill before":
                raise Killed()
            for attr in fp.USES[stage]:
                for path in fp.files_of(getattr(sample, attr)):
                    if not os.path.isfile(path):
                        raise AssertionError("%s %s: no %s" % (sample.name, stage, path))
            getattr(self, "_" + stage.split()[0].lower())(sample, settings, folder)
            log_path = os.path.join(folder, {
                F: sample.name + "_logFile.txt", A: sample.name + "/logFile.log",
                G: sample.name + settings.filtered_suffix() + "_1_logFile.txt",
                N: sample.name + "_genome.fasta_logFile.txt",
                S: sample.name + settings.filtered_suffix() + "_logFile.txt"}[stage])
            self._write(log_path)
            if outcome == "kill after":
                raise Killed()
            if outcome == "fail":
                for attr in fp.MAKES[stage]:
                    setattr(sample, attr, None)
                marker = os.path.join(folder, sample.name + "_marker")
                return batch.SampleResult(sample.name, ok=False, stage="step x", reason="tool exited 1", marker=marker)
            if outcome == "none":
                sample.no_reads = batch.NO_HCMV_READS
            return batch.SampleResult(sample.name, ok=True, log=log_path, genome=sample.genome if stage == A else None,
                                      warnings=["check this", "and this"] if outcome in ("warn", "none") else [],
                                      no_reads=sample.no_reads if stage == F else None)
        return run

    def _reads(self, sample, settings, folder):
        base = os.path.join(folder, sample.name + settings.filtered_suffix())
        sample.filtered = (base + "_1.fastq", base + "_2.fastq")
        sample.deduplicated = (base + "_dd_1.fastq", base + "_dd_2.fastq")
        self._write(*(sample.filtered + sample.deduplicated))
        sample.statistics = [100.5, "90.0"]

    def _assembly(self, sample, settings, folder):
        self._write(os.path.join(folder, sample.name + ".conf"))
        os.mkdir(os.path.join(folder, sample.name))
        sample.genome = os.path.join(folder, sample.name + "_genome.fasta")
        self._write(sample.genome)

    def _genotyping(self, sample, settings, folder):
        self._write(os.path.join(folder, sample.name + settings.filtered_suffix() + "_1_IDCard.txt"))

    def _annotation(self, sample, settings, folder):
        base = os.path.join(folder, os.path.basename(sample.genome))
        sample.gff, sample.cds = base + "_annotation.gff", base + "_cds.fasta"
        self._write(sample.gff, sample.cds)

    def _snp(self, sample, settings, folder):
        self._write(os.path.join(folder, sample.name + settings.filtered_suffix() + "_SNPs.vcf"))


class Resume(test_fullpipeline.Run):

    def setUp(self):
        super().setUp()
        patch = mock.patch.object(readsfilteringpipeline, "_statistics_rows", lambda settings: (["Original", "Kept"], []))
        patch.start()
        self.addCleanup(patch.stop)

    def run_all(self, outcomes=None, resume=False, mark="", settings=None, **options):
        self.stand_in = Stages(outcomes, mark)
        self.logged = []
        self.result = fp.run_all(settings or self.settings(), log=self.logged.append, stages=self.stand_in.stages(),
                                 command_line="run_pipeline.py --reads x", resume=resume, **options)
        return self.result

    def killed(self, outcomes, **options):
        with self.assertRaises(Killed):
            self.run_all(outcomes, **options)

    def rows(self):
        with open(os.path.join(self.out, "run_summary.tsv")) as fh:
            return [tuple(line.rstrip("\n").split("\t")) for line in fh if not line.startswith("#")][1:]

    def path(self, *parts):
        return os.path.join(self.out, *parts)


class CarryingOn(Resume):

    def test_a_killed_run_carries_on_from_the_stage_it_was_in(self):
        self.sample("a")
        self.sample("b")
        self.killed({("a", G): "kill after"})
        result = self.run_all(resume=True)
        self.assertEqual(result.problems, [])
        self.assertEqual(self.stand_in.calls, [("a", G), ("a", N), ("a", S)] + [("b", stage) for stage in fp.STAGES])
        self.assertEqual(self.rows(), [(name, stage, "ok") for name in "ab" for stage in fp.STAGES])
        self.assertEqual(result.exit_code, 0)

    def delivered(self):
        """Every file of the run but its own records, with its text ({out} for the output folder)."""
        found = {}
        for folder, _, names in os.walk(self.out):
            for name in names:
                path = os.path.join(folder, name)
                if name not in ("run_state.jsonl", "run_settings.txt", ".run.lock"):
                    with open(path) as fh:
                        found[os.path.relpath(path, self.out)] = fh.read().replace(self.out, "{out}")
        return found

    def test_a_kill_at_any_point_ends_as_an_uninterrupted_run_would(self):
        for name in ("a", "b", "n"):
            self.sample(name)
        always = {("a", N): "warn", ("b", A): "fail", ("n", F): "none"}
        self.run_all(always)
        whole, code = self.delivered(), self.result.exit_code
        points = list(self.stand_in.calls)
        self.assertEqual(len(points), 9)   # a: all 5; b: 3 (assembly fails); n: filtering only
        self.assertIn("1_readsFiltering/summaryTable.txt", whole)
        for point in points:
            for when in ("kill before", "kill after"):
                with self.subTest(point=point, when=when):
                    shutil.rmtree(self.out)
                    self.killed({**always, point: when})
                    self.run_all(always, resume=True)
                    self.assertEqual(self.result.problems, [])
                    self.assertEqual(self.delivered(), whole)
                    self.assertEqual(self.result.exit_code, code)

    def test_a_kill_after_the_last_stage_still_gets_its_summaries(self):
        self.sample("a")
        with mock.patch.object(batch, "write_summary", side_effect=Killed):
            self.killed({})
        self.assertFalse(os.path.exists(self.path("2_assembly", "batch_summary.txt")))
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [])
        with open(self.path("2_assembly", "batch_summary.txt")) as fh:
            self.assertEqual(fh.read(), "1 of 1 samples completed.\n")

    def test_killed_again_and_again(self):
        self.sample("a")
        self.sample("b")
        self.killed({("a", A): "kill after"})
        self.killed({("a", G): "kill before"}, resume=True)
        self.killed({("b", S): "kill after"}, resume=True)
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("b", S)])
        self.assertEqual(self.result.exit_code, 0)


class FromAnotherFolder(Resume):
    """#354: a run started with relative paths is carried on from another working folder, with the same
    paths given relative to that one."""

    def test_a_resume_from_another_folder_carries_on(self):
        self.sample("a")
        self.sample("b")
        elsewhere = os.path.join(self.dir, "elsewhere")
        os.mkdir(elsewhere)
        opened = []

        class OpensItsReads(Stages):
            def _reads(self, sample, settings, folder):
                os.chdir(folder)   # the real stages work in their own folder
                for path in (sample.read1, sample.read2):
                    with open(path):
                        opened.append(path)
                super()._reads(sample, settings, folder)

        def run_all(settings, outcomes=None, resume=False):
            self.stand_in = OpensItsReads(outcomes)
            return fp.run_all(settings, log=lambda text: None, stages=self.stand_in.stages(), command_line="x",
                              resume=resume)

        os.chdir(self.dir)
        with self.assertRaises(Killed):
            run_all(self.settings(reads_dir="reads", out_dir="results"), {("a", G): "kill after"})
        os.chdir(elsewhere)
        result = run_all(self.settings(reads_dir=os.path.join("..", "reads"), out_dir=os.path.join("..", "results")),
                         resume=True)
        self.assertEqual(result.problems, [])
        self.assertEqual(self.stand_in.calls, [("a", G), ("a", N), ("a", S)] + [("b", stage) for stage in fp.STAGES])
        self.assertEqual(self.rows(), [(name, stage, "ok") for name in "ab" for stage in fp.STAGES])
        self.assertEqual(opened, [os.path.join(self.reads, name + end) for name in "ab"
                                  for end in ("_1.fastq", "_2.fastq")])


class WhatIsRunAgain(Resume):

    def test_unfinished_stages_come_before_failed_ones(self):
        self.sample("a")
        self.sample("b")
        self.killed({("a", A): "fail", ("a", G): "kill before"})
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("a", G)] + [("b", stage) for stage in fp.STAGES]
                         + [("a", A), ("a", N), ("a", S)])
        self.assertEqual(self.rows(), [(name, stage, "ok") for name in "ab" for stage in fp.STAGES])

    def test_a_stage_that_fails_in_a_resumed_run_isnt_tried_twice_in_it(self):
        self.sample("a")
        self.sample("b")
        self.killed({("b", F): "kill before"})
        self.run_all({("b", A): "fail"}, resume=True)
        self.assertEqual(self.stand_in.calls, [("b", F), ("b", A), ("b", G)])
        self.assertEqual(self.result.exit_code, 1)

    def test_a_failure_that_repeats_skips_what_needs_it_again(self):
        self.sample("a")
        self.run_all({("a", A): "fail"})
        self.run_all({("a", A): "fail"}, resume=True)
        self.assertEqual(self.stand_in.calls, [("a", A)])
        self.assertEqual(self.rows()[1:], [
            ("a", A, "FAILED (tool exited 1 in step x)"), ("a", G, "ok"),
            ("a", N, "skipped (assembly FAILED)"), ("a", S, "skipped (assembly FAILED)")])

    def test_a_sample_with_no_hcmv_reads_stays_skipped(self):
        self.sample("a")
        self.run_all({("a", F): "none"})
        self.run_all(resume=True)
        self.assertEqual((self.stand_in.calls, self.result.exit_code), ([], 0))
        self.assertEqual(self.rows()[1], ("a", A, "skipped (no reads match HCMV)"))

    def test_an_old_failure_stays_in_the_record(self):
        self.sample("a")
        self.run_all({("a", A): "fail"})
        self.run_all(resume=True)
        with open(self.path("run_state.jsonl")) as fh:
            events = [json.loads(line) for line in fh]
        self.assertEqual([e["text"] for e in events if e.get("stage") == A], ["FAILED (tool exited 1 in step x)", "ok"])


class TheEarlierAttempt(Resume):

    def test_clearing_a_sample_leaves_the_one_whose_name_it_begins(self):
        self.sample("s1")
        self.sample("s10")
        self.run_all({("s1", F): "fail", ("s10", A): "fail"}, mark=" first")
        kept = self.path("1_readsFiltering", "s10_nh_tr_1.fastq")
        self.run_all({("s1", A): "fail"}, resume=True, mark=" second")
        with open(kept) as fh:
            self.assertEqual(fh.read(), "s10_nh_tr_1.fastq first\n")
        with open(self.path("1_readsFiltering", "s1_nh_tr_1.fastq")) as fh:
            self.assertEqual(fh.read(), "s1_nh_tr_1.fastq second\n")

    def test_a_kept_samples_files_are_untouched(self):
        self.sample("a")
        self.sample("b")
        self.killed({("b", F): "kill before"}, mark=" first")
        self.run_all(resume=True, mark=" second")
        with open(self.path("2_assembly", "a_genome.fasta")) as fh:
            self.assertEqual(fh.read(), "a_genome.fasta first\n")

    def test_the_scratch_folders_a_kill_left_are_removed(self):
        self.sample("a")
        self.killed({("a", G): "kill before"})
        left = [self.path("2_assembly", ".scratch_assembly_x1"), self.path("5_snpCalling", "a", ".scratch_snpcalling_x2")]
        for folder in left:
            os.makedirs(folder)
            open(os.path.join(folder, "big.bam"), "w").close()
        self.run_all(resume=True)
        self.assertEqual([p for p in left if os.path.exists(p)], [])


class TheRecord(Resume):

    def test_a_last_line_cut_short_counts_as_unfinished(self):
        self.sample("a")
        self.killed({("a", N): "kill before"})
        with open(self.path("run_state.jsonl"), "rb+") as fh:
            fh.seek(-30, os.SEEK_END)
            fh.truncate()
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("a", G), ("a", N), ("a", S)])
        with open(self.path("run_state.jsonl")) as fh:
            lines = fh.read().splitlines()
        self.assertEqual(sum(line.startswith('{"event": "run"') for line in lines), 2)   # not joined to the broken one
        self.run_all(resume=True)   # what was added after the broken line is read
        self.assertEqual((self.stand_in.calls, self.result.exit_code), ([], 0))

    def test_the_output_folder_can_be_moved(self):
        self.sample("a")
        self.killed({("a", S): "kill before"})
        moved = os.path.join(self.dir, "moved")
        os.rename(self.out, moved)
        self.out = moved
        self.run_all(resume=True)
        self.assertEqual((self.stand_in.calls, self.result.exit_code), ([("a", S)], 0))


class WhatRefuses(Resume):
    """Every refusal comes before anything is run or changed."""

    def setUp(self):
        super().setUp()
        self.version = {"commit": "c" * 40, "changes": False, "locks": {"current": "l1", "lofreq": "l2"}}
        patch = mock.patch.object(fp.runrecord, "gracy_version", lambda installation, envs: json.loads(json.dumps(self.version)))
        patch.start()
        self.addCleanup(patch.stop)

    def times(self):   # the lock file aside: the run takes the lock before it can tell
        return {name: os.stat(self.path(name)).st_mtime_ns for name in os.listdir(self.out) if name != ".run.lock"}

    def refused(self, *problems, **options):
        before = self.times()
        result = self.run_all(resume=True, **options)
        self.assertEqual(result.problems, list(problems))
        self.assertEqual((self.stand_in.calls, result.exit_code), ([], 1))
        self.assertEqual(self.times(), before)

    def test_a_folder_holding_a_run_needs_resume(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        result = self.run_all()
        self.assertEqual(result.problems, ["%s: holds a run already (add --resume to carry it on, or choose a new "
                                           "folder)" % self.out])
        self.assertEqual(self.stand_in.calls, [])

    def test_a_folder_holding_something_else(self):
        self.sample("a")
        os.mkdir(self.out)
        open(self.path("run_summary.tsv"), "w").close()
        self.refused("%s: not empty, and there is no run in it that can be carried on: not a GRACy run, or one "
                     "started by a version before --resume (choose a new folder)" % self.out)

    def test_resume_starts_a_run_in_a_new_folder(self):
        self.sample("a")
        self.assertEqual(self.run_all(resume=True).exit_code, 0)
        self.assertEqual(len(self.stand_in.calls), 5)

    def test_settings_that_change_the_results(self):
        self.sample("a")
        db, template = os.path.join(self.dir, "db.txt"), os.path.join(self.dir, "lab.conf")
        shutil.copy(os.path.join(REPO, "src", "scripts", "assembly", "assembly.conf"), template)
        with open(db, "w") as fh:
            fh.write("one\n")
        mine = dict(genotyping_db=db, assembly_template=template)
        self.killed({("a", G): "kill before"}, settings=self.settings(**mine))
        other = os.path.join(self.dir, "host", "hg19")
        for end in (".1.bt2", ".rev.1.bt2"):
            open(other + end, "w").close()
        text = "%s differs from the run being resumed (%s; now %s)"
        self.refused(text % ("host index", self.host, other), settings=self.settings(host_index=other, **mine))
        self.refused(text % ("host index", self.host, "none: --no-host-removal"),
                     settings=self.settings(host_index=None, **mine))
        self.refused("adapters differ from the run being resumed (detected; now ACGTACGT and TTGACCAA)",
                     settings=self.settings(adapter1="ACGTACGT", adapter2="TTGACCAA", **mine))
        with open(db, "a") as fh:
            fh.write("two\n")
        with open(template, "a") as fh:
            fh.write("# edited\n")
        self.refused("the contents of the genotyping database (%s) differ from the run being resumed" % db,
                     "the contents of the assembly template (%s) differ from the run being resumed" % template,
                     settings=self.settings(**mine))

    def test_poly_g_trimming_changes_the_results(self):
        # #417: one run is never half trimmed.
        self.sample("a")
        self.killed({("a", G): "kill before"})
        self.refused("poly-G trimming differs from the run being resumed (auto; now off)",
                     settings=self.settings(poly_g="off"))

    def test_a_run_from_before_poly_g_trimming_was_off(self):
        # A run recorded without the setting ran with --no_poly_g on every sample: it resumes as off.
        self.sample("a")
        self.killed({("a", G): "kill before"})
        with open(self.path("run_state.jsonl")) as fh:
            lines = [json.loads(line) for line in fh]
        for line in lines:
            line.get("settings", {}).pop("poly-G trimming", None)
        with open(self.path("run_state.jsonl"), "w") as fh:
            fh.writelines(json.dumps(line) + "\n" for line in lines)
        self.refused("poly-G trimming differs from the run being resumed (off: it was started before the setting, "
                     "with poly-G trimming off; now auto). Add --poly-g off to carry it on")
        self.run_all(resume=True, settings=self.settings(poly_g="off"))
        self.assertEqual(self.result.problems, [])

    def test_threads_and_memory_may_change(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        self.run_all(resume=True, settings=self.settings(threads=2, memory_gb=64))
        self.assertEqual(self.result.exit_code, 0)

    def test_a_copy_of_the_same_template_elsewhere_is_fine(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        template = os.path.join(self.dir, "copy.conf")
        shutil.copy(fp.assemblyconf.DEFAULT_TEMPLATE, template)
        self.run_all(resume=True, settings=self.settings(assembly_template=template))
        self.assertEqual(self.result.problems, [])

    def test_another_version_of_gracy(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        self.version["commit"] = "d" * 40
        self.version["locks"]["lofreq"] = "l3"
        self.refused("GRACy has changed since the run being resumed: commit %s, now %s; env locks changed: lofreq "
                     "(add --allow-version-change to carry on with both versions)" % ("c" * 40, "d" * 40))
        self.run_all(resume=True, allow_version_change=True)
        self.assertEqual(self.result.exit_code, 0)
        with open(self.path("run_state.jsonl")) as fh:
            events = [json.loads(line) for line in fh]
        self.assertEqual([e["commit"][0] for e in events if e["event"] == "stage"], ["c", "d", "d", "d", "d"])

    def test_the_version_is_compared_with_the_last_resume(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        self.version["commit"] = "d" * 40
        self.killed({("a", N): "kill before"}, resume=True, allow_version_change=True)
        self.run_all(resume=True)
        self.assertEqual(self.result.problems, [])

    def test_a_finished_run_needs_nothing_so_the_version_doesnt_matter(self):
        self.sample("a")
        self.run_all()
        self.version["commit"] = "d" * 40
        self.run_all(resume=True)
        self.assertEqual((self.result.problems, self.stand_in.calls, self.result.exit_code), ([], [], 0))


class WhatChangedSince(Resume):

    def read(self, name):
        return os.path.join(self.reads, name)

    def grow(self, name):
        with open(self.read(name), "a") as fh:
            fh.write("@r2\nACGT\n+\nIIII\n")

    def problems(self, *expected):
        self.run_all(resume=True)
        self.assertEqual((self.result.problems, self.stand_in.calls), (list(expected), []))

    def test_reads_of_another_size_under_kept_results(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        size = os.path.getsize(self.read("a_2.fastq"))
        self.grow("a_2.fastq")
        self.problems("%s: its size has changed since a's results were made from it (%d bytes, now %d)"
                      % (self.read("a_2.fastq"), size, os.path.getsize(self.read("a_2.fastq"))))

    def test_replacing_the_reads_of_a_sample_with_nothing_kept(self):
        self.sample("a")
        self.run_all({("a", F): "fail"})   # e.g. a file cut short by a copy: the user copies it again
        self.grow("a_2.fastq")
        self.run_all(resume=True)
        self.assertEqual((self.result.problems, self.result.exit_code), ([], 0))

    def test_new_samples_are_run(self):
        self.sample("b")
        self.killed({("b", G): "kill before"})
        self.sample("a")
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("a", stage) for stage in fp.STAGES] + [("b", G), ("b", N), ("b", S)])
        self.assertIn("New in %s: a" % self.reads, "".join(self.logged))
        self.assertEqual([row[0] for row in self.rows()], ["a"] * 5 + ["b"] * 5)
        report = [text for text in self.logged if text.startswith("Resuming the run")]
        self.assertEqual(len(report), 1)
        self.assertFalse(report[0].endswith("\n"), report)   # #399: a line, as the windows print them

    def test_raw_reads_gone_or_compressed_after_filtering(self):
        for name in "abc":
            self.sample(name)
        self.killed({("c", A): "kill before"})
        for mate in "12":
            os.remove(self.read("a_%s.fastq" % mate))
            os.rename(self.read("b_%s.fastq" % mate), self.read("b_%s.fastq.gz" % mate))
        os.remove(self.read("c_1.fastq"))
        self.run_all(resume=True)
        self.assertEqual((self.result.problems, self.result.exit_code), ([], 0))
        self.assertEqual(self.stand_in.calls, [("c", stage) for stage in fp.STAGES[1:]])
        self.assertEqual(len(self.rows()), 15)

    def test_the_whole_reads_folder_gone_after_filtering(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        shutil.rmtree(self.reads)
        self.run_all(resume=True)
        self.assertEqual((self.result.problems, self.result.exit_code), ([], 0))

    def test_raw_reads_gone_before_filtering(self):
        self.sample("a")
        self.sample("b")
        self.killed({("b", F): "kill before"})
        for mate in "12":
            os.remove(self.read("b_%s.fastq" % mate))
        self.problems("b: its reads are no longer in %s, so it can't be finished" % self.reads)

    def test_filtered_reads_gone_are_made_again(self):
        self.sample("a")
        self.killed({("a", G): "kill before"})
        os.remove(self.path("1_readsFiltering", "a_nh_tr_2.fastq"))
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("a", F), ("a", G), ("a", N), ("a", S)])   # the assembly is kept
        self.assertIn("a: reads filtering runs again (some of what it made is gone)", "".join(self.logged))

    def test_filtered_reads_and_raw_reads_gone(self):
        self.sample("a")
        self.killed({("a", G): "kill before"})
        for path in (self.path("1_readsFiltering", "a_nh_tr_2.fastq"), self.read("a_1.fastq"), self.read("a_2.fastq")):
            os.remove(path)
        self.problems("a: its reads are no longer in %s, so it can't be finished" % self.reads)

    def test_an_output_nothing_needs_is_not_missed(self):
        self.sample("a")
        self.sample("b")
        self.killed({("b", A): "kill before"})
        shutil.rmtree(self.path("3_genotyping"))
        os.remove(self.path("1_readsFiltering", "a_nh_tr_1.fastq"))
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [("b", stage) for stage in fp.STAGES[1:]])

    def test_made_again_by_another_version_takes_the_stages_after_it_along(self):
        self.sample("a")
        with mock.patch.object(fp.runrecord, "gracy_version", lambda *args: {"commit": "c", "changes": False, "locks": {}}):
            self.killed({("a", N): "kill before"})
        os.remove(self.path("1_readsFiltering", "a_nh_tr_2.fastq"))
        with mock.patch.object(fp.runrecord, "gracy_version", lambda *args: {"commit": "d", "changes": False, "locks": {}}):
            self.run_all(resume=True, allow_version_change=True)
        self.assertEqual(self.stand_in.calls, [("a", stage) for stage in fp.STAGES])

    def test_no_stage_runs_twice_when_both_passes_need_what_is_gone(self):
        self.sample("a")
        with mock.patch.object(fp.runrecord, "gracy_version", lambda *args: {"commit": "c", "changes": False, "locks": {}}):
            self.killed({("a", A): "fail", ("a", G): "kill before"})
        os.remove(self.path("1_readsFiltering", "a_nh_tr_2.fastq"))
        with mock.patch.object(fp.runrecord, "gracy_version", lambda *args: {"commit": "d", "changes": False, "locks": {}}):
            self.run_all(resume=True, allow_version_change=True)
        self.assertEqual(sorted(self.stand_in.calls), sorted(("a", stage) for stage in fp.STAGES))
        self.assertIn(": 0 finished stages kept.", "".join(self.logged))


class OneRunAtATime(Resume):

    def test_a_second_run_in_the_folder_is_refused_while_the_first_is_going(self):
        self.sample("a")
        seen = []
        stand_in = Stages()
        stages = stand_in.stages()

        def assembly(sample, *args):
            scratch = args[2]
            seen.append(self.run_all(resume=True).problems + self.run_all().problems)
            self.assertTrue(os.path.isdir(scratch))   # the live run's scratch folder
            self.assertEqual(self.stand_in.calls, [])
            return stand_in.stages()[A](sample, *args)
        stages[A] = assembly
        result = fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        self.assertEqual(result.exit_code, 0)
        self.assertEqual(len(seen[0]), 2)
        for problem in seen[0]:
            self.assertRegex(problem, r"^%s: another run is using this folder \(started \d{4}-\d\d-\d\d "
                                      r"\d\d:\d\d:\d\d on \S+, process %d\)$" % (self.out, os.getpid()))

    def test_a_killed_run_leaves_the_folder_unlocked(self):
        self.sample("a")
        self.killed({("a", A): "kill before"})
        self.assertTrue(os.path.exists(self.path(".run.lock")))
        self.assertEqual(self.run_all(resume=True).problems, [])

    def test_a_folder_with_only_a_lock_file_is_empty(self):   # a run killed before it recorded anything
        self.sample("a")
        for resume in (False, True):
            os.mkdir(self.out)
            open(self.path(".run.lock"), "w").close()
            self.assertEqual(self.run_all(resume=resume).problems, [])
            shutil.rmtree(self.out)

    def test_a_filesystem_without_locks_is_warned_about(self):
        self.sample("a")
        with mock.patch("fcntl.flock", side_effect=OSError(errno.ENOLCK, "No locks available")):
            self.run_all()
        self.assertEqual(self.result.exit_code, 0)
        self.assertIn("WARNING: the output folder's filesystem doesn't support locks (No locks available), so GRACy "
                      "can't tell if another run is using it", "".join(self.logged))
        warning = [text for text in self.logged if text.startswith("WARNING")]
        self.assertFalse(warning[0].endswith("\n"), warning)   # #399


if __name__ == "__main__":
    unittest.main()
