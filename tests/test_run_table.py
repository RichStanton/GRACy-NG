"""run_table.tsv of the one-command pipeline (fullpipeline.py, runfigures.py), #425: a row per sample, a
column per stage, each stage's result with its key figures, and where its log is.

Stand-in stages (test_pipeline_resume.Stages) that write the real ones' files; the figures come from
those files, here written as the real stages write them. The real ones are checked in
tests/harness/smoke_pipeline.py.
"""

import os
import sys
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))
sys.path.insert(0, os.path.join(REPO, "tests"))

import fullpipeline as fp  # noqa: E402
import readsfilteringpipeline  # noqa: E402
import runfigures  # noqa: E402
import test_pipeline_resume  # noqa: E402
from test_pipeline_resume import F, A, G, N, S  # noqa: E402

LOGS = [stage + " log" for stage in fp.STAGES]


class Table(test_pipeline_resume.Resume):

    def table(self):
        """run_table.tsv as sample -> {column: cell}, and its header."""
        with open(self.path("run_table.tsv")) as fh:
            header, *rows = [line.rstrip("\n").split("\t") for line in fh]
        for row in rows:
            self.assertEqual(len(row), len(header), row)
        self.assertEqual(header[0], "sample")
        self.header = header
        return {row[0]: dict(zip(header, row)) for row in rows}


class TheTable(Table):

    def test_a_row_per_sample_and_a_column_per_stage(self):
        self.sample("b")
        self.sample("a")
        self.run_all({("a", A): "fail", ("b", N): "warn"})
        table = self.table()
        self.assertEqual(self.header, ["sample"] + list(fp.STAGES) + LOGS)
        self.assertEqual(list(table), ["a", "b"])
        self.assertEqual(table["a"][A], "FAILED (tool exited 1 in step x)")
        self.assertEqual(table["a"][N], "skipped (assembly FAILED)")
        self.assertEqual(table["b"][N], "warnings (check this; and this)")

    def test_every_sample_has_a_row_from_the_start_and_unfinished_stages_are_empty(self):
        self.sample("a")
        self.sample("b")
        self.killed({("a", G): "kill before"})
        table = self.table()
        self.assertTrue(table["a"][A].startswith("ok"))
        self.assertEqual([table["a"][stage] for stage in (G, N, S)], ["", "", ""])
        self.assertEqual(set(list(table["b"].values())[1:]), {""})

    def test_a_resume_completes_it(self):
        self.sample("a")
        self.killed({("a", G): "kill before"})
        self.run_all(resume=True)
        self.assertNotIn("", self.table()["a"].values())

    def test_a_finished_run_without_one_gets_it_on_a_resume(self):   # a run from before #425
        self.sample("a")
        self.run_all()
        before = self.table()
        os.remove(self.path("run_table.tsv"))
        self.run_all(resume=True)
        self.assertEqual(self.stand_in.calls, [])
        self.assertEqual(self.table(), before)

    def test_the_logs_are_named_relative_to_the_output_folder(self):
        self.sample("a")
        self.run_all({("a", A): "fail"})   # a failed stage's too: that's when it's needed
        row = self.table()["a"]
        self.assertEqual([row[column] for column in LOGS], [
            "1_readsFiltering/a_logFile.txt", "2_assembly/a/logFile.log", "3_genotyping/a_nh_tr_1_logFile.txt",
            "", ""])

    def test_the_snp_calling_log_is_in_the_samples_folder(self):
        self.sample("a")
        self.run_all()
        self.assertEqual(self.table()["a"][S + " log"], "5_snpCalling/a/a_nh_tr_logFile.txt")

    def test_a_reason_with_line_breaks_stays_in_its_cell(self):
        self.sample("a")
        stages = test_pipeline_resume.Stages().stages()

        def raises(*args):
            raise RuntimeError("one\ntwo\tthree")
        stages[G] = raises
        fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        self.assertEqual(self.table()["a"][G], "FAILED (RuntimeError: one two three)")

    def test_the_run_says_where_it_is(self):
        self.sample("a")
        self.run_all()
        self.assertIn(self.path("run_table.tsv"), self.logged[-1])


class TheFigures(Table):
    """In the table, from what the stages wrote."""

    def test_a_completed_stages_figures_follow_its_result(self):
        self.sample("a")
        stages = test_pipeline_resume.Stages({("a", S): "warn"}).stages()
        snp_calling = stages[S]

        def calls_two(sample, settings, folder, scratch, log):
            result = snp_calling(sample, settings, folder, scratch, log)
            with open(os.path.join(folder, "a_nh_tr_SNPs.vcf"), "w") as fh:
                fh.write("##fileformat=VCFv4.0\n#CHROM\tPOS\ng\t10\ng\t20\n")
            return result
        stages[S] = calls_two
        fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        self.assertEqual(self.table()["a"][S], "warnings (check this; and this) [2 SNPs]")

    def test_reads_filterings_come_from_its_statistics(self):
        labels = ["Original reads", "Number Reads after host reads removal", "Number Reads after adaptor trimming",
                  "Number Reads after deduplication"]
        self.sample("a")
        stages = test_pipeline_resume.Stages().stages()
        filtering = stages[F]

        def counts(sample, *args):
            result = filtering(sample, *args)
            sample.statistics = [2000.0, "500.0", "400.0", "100.0"]
            return result
        stages[F] = counts
        with mock.patch.object(readsfilteringpipeline, "_statistics_rows", lambda settings: (labels, None)):
            fp.run_all(self.settings(), log=lambda text: None, stages=stages, command_line="x")
        self.assertEqual(self.table()["a"][F],
                         "ok [2,000 reads; 75.0% removed as host; 400 kept, 100 after deduplication]")

    def test_one_that_cant_be_read_is_left_out_and_the_run_goes_on(self):
        self.sample("a")
        with mock.patch.object(runfigures, "assembly", side_effect=RuntimeError("a bug")):
            result = self.run_all()
        self.assertEqual(result.exit_code, 0)
        self.assertEqual(self.table()["a"][A], "ok")


class EachStages(Table):

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def test_reads_filtering_as_its_rows_are_really_named(self):
        for host, expected in ((self.host, "2,000 reads; 75.0% removed as host; 400 kept, 100 after deduplication"),
                               (None, "2,000 reads; 400 kept, 100 after deduplication")):
            with self.subTest(host=host):
                labels, _ = LABELS(fp.filtering_settings(self.settings(host_index=host), scratch_dir=""))
                values = {"Original reads": 2000.0, "Number Reads after host reads removal": "500.0",
                          "Number Reads after adaptor trimming": "400.0", "Number Reads after deduplication": "100.0"}
                self.assertEqual(runfigures.reads_filtering({label: values.get(label, "1") for label in labels}),
                                 expected)

    def test_reads_filtering_that_left_no_reads(self):   # its later steps count 0 (#289)
        self.assertEqual(runfigures.reads_filtering({
            "Original reads": 2000.0, "Number Reads after host reads removal": "0.0",
            "Number Reads after adaptor trimming": "0.0", "Number Reads after deduplication": "0.0"}),
            "2,000 reads; 100.0% removed as host; 0 kept, 0 after deduplication")

    def test_a_genomes_length_and_unknown_bases(self):
        self.assertEqual(runfigures.assembly(self.write("g.fasta", ">g\n" + "ACGT" * 300 + "\nNNnA\n")),
                         "1,204 bp, 3 unknown (N)")
        self.assertEqual(runfigures.assembly(self.write("g.fasta", ">g\nACGT\nAC\n")), "6 bp")

    def test_genotypings_coverage_breadth_and_genes_called(self):
        card = self.write("card.txt", "rl5a\tG1\t1.0\t62\t5\nrl6\nul1\tG6\t0.86\t9\t9\tG3\t0.14\t9\t9\n")
        log = self.write("log.txt", "x\nAverage coverage, over the reference positions reads reach: 34.3893\n"
                                    "Breadth (Merlin covered by at least one read): 74.1%\n")
        self.assertEqual(runfigures.genotyping(card, log),
                         "34.4-fold coverage; 74.1% of Merlin covered; genotypes called in 2 of 3 genes")

    def test_genotyping_with_a_log_from_an_older_gracy(self):
        card = self.write("card.txt", "rl5a\tG1\t1.0\t62\t5\n")
        self.assertEqual(runfigures.genotyping(card, self.write("log.txt", "x\n")), "genotypes called in 1 of 1 gene")

    def test_the_number_of_snps(self):
        header = "##fileformat=VCFv4.0\n#CHROM\tPOS\n"
        for calls, expected in (("", "0 SNPs"), ("g\t1\n", "1 SNP"), ("g\t1\n" * 1200, "1,200 SNPs")):
            self.assertEqual(runfigures.snp_calling(self.write("s.vcf", header + calls)), expected)


LABELS = readsfilteringpipeline._statistics_rows


if __name__ == "__main__":
    unittest.main()
