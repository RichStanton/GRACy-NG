"""smoke_pipeline.py — end-to-end smoke test of the one-command pipeline (#234).

Runs the real command, src/scripts/run_pipeline.py, as a user would, on testDataset/reads (merlin,
merlinVar), with host removal against a stand-in host index, and checks that every sample completed
every stage, and that each stage folder passes that stage's own smoke checks:

  run           exit code 0; run_table.tsv: a row per sample, with figures and logs; run_summary.tsv: every sample x stage "ok" or "warnings (...)", and
                "host reads removed: yes"; run_settings.txt; no scratch folder left
  1_readsFiltering  summaryTable.txt: both samples, read counts never increase from step to step, the
                original reads cover >= 95% of Merlin with >= 90% mapping (smoke_readsfiltering's bars)
  2_assembly    each sample's genome is plausible (smoke_assembly.check_plausible), with no
                low-coverage stretch listed (smoke_assembly.check_low_coverage)
  3_genotyping  each ID card agrees with Merlin's genotypes as smoke_genotyping requires
  4_annotation  each genome's annotation as smoke_annotation.check_annotation requires
  5_snpCalling/<sample>/  SNP calling used the sample's own genome (the VCF's contig is the genome's
                record; its tools.log names the genome, GFF and CDS); at most 5 passing SNVs outside
                the genome's repeats (reads against their own consensus; calls in the repeats are
                listed, not counted: in_repeat);
                its SNP table matches its _snpEffect.txt (smoke_snpcalling.check_snp_table)

The stand-in host is a seeded random 10 kb sequence, not the Merlin window smoke_readsfiltering uses:
in a full run, a Merlin window would remove 10 kb of the reads the assembly and genotyping need.
Host removal still runs (and removes next to nothing).

Not byte-compared with the stage goldens: the settings differ (no recoding, host removal on, each
sample its own SNP reference). Memory-heavy (assembly): run it alone, or on CI (smoke.yml, job
`pipeline`).

--resume (#236) runs the command twice in two output folders: once uninterrupted (checked as above), and
once killed with SIGKILL, tools and all, while the first sample's SPAdes runs, then carried on with
--resume. The resumed run must keep the finished stage, pass the same checks, and deliver the same files
as the uninterrupted one (deliverables: logs, plots and BAMs, which hold times and paths, aside).

  bash tests/harness/smoke_pipeline.sh [--resume] [--run-dir DIR] [--threads N] [--memory-gb N]
"""

import json
import os
import random
import signal
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import module_smoke as ms  # noqa: E402
import smoke_annotation  # noqa: E402
import smoke_assembly  # noqa: E402
import smoke_genotyping  # noqa: E402
import smoke_readsfiltering  # noqa: E402
import smoke_snpcalling  # noqa: E402

REPO = ms.REPO
READS = REPO / "testDataset" / "reads"
SAMPLES = ("merlin", "merlinVar")
STAGES = ("reads filtering", "assembly", "genotyping", "annotation", "SNP calling")
HOST_LENGTH, HOST_SEED = 10000, 234
MAX_OWN_REFERENCE_SNVS = 5  # outside the genome's repeats (see in_repeat)
REPEAT_FLANK = 30            # bp either side of a call, looked for elsewhere in the genome
_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
FILTERED = "_nh_tr"          # what reads filtering appends with host removal and trimming on


def write_host_index(folder):
    """A bowtie2 index of a seeded random 10 kb sequence; returns its prefix."""
    folder.mkdir(parents=True, exist_ok=True)
    rng = random.Random(HOST_SEED)
    fasta = folder / "host.fasta"
    fasta.write_text(">stand_in_host\n%s\n" % "".join(rng.choice("ACGT") for _ in range(HOST_LENGTH)))
    bin_ = REPO / "src" / "condaCurrent" / "bin"
    subprocess.run([str(bin_ / "python"), str(bin_ / "bowtie2-build"), "-q", str(fasta), str(folder / "host")],
                   check=True)
    return folder / "host"


def prepare(run_dir, threads, memory_gb):
    """Make the reads folder and host index; returns the command, without --out."""
    reads = run_dir / "reads"
    reads.mkdir(parents=True)
    for s in SAMPLES:
        for mate in (1, 2):
            (reads / ("%s_%d.fastq" % (s, mate))).symlink_to(READS / ("%s_%d.fastq" % (s, mate)))
    host = write_host_index(run_dir / "host")
    return [sys.executable, str(REPO / "src" / "scripts" / "run_pipeline.py"), "--reads", str(reads),
            "--host-index", str(host), "--threads", str(threads), "--memory-gb", str(memory_gb)]


def run(command, out):
    """Run the command into `out`; returns its exit code."""
    command = command + ["--out", str(out)]
    print("$ " + " ".join(command), flush=True)
    started = time.time()
    code = subprocess.run(command).returncode
    print("the pipeline ran in %.0f s, exit code %d" % (time.time() - started, code), flush=True)
    return code


def run_order():
    """The samples in the run's order, the read 1 files' (readpairs.pair_reads): merlinVar_1 sorts before merlin_1."""
    return sorted(SAMPLES, key=lambda s: s + "_1.fastq")


def kill_during_assembly(command, out):
    """Run the command into `out` and kill it, with every tool it started, once the first sample's SPAdes
    is running. Returns the problems."""
    command = command + ["--out", str(out)]
    print("$ " + " ".join(command) + "   # to be killed", flush=True)
    process = subprocess.Popen(command, start_new_session=True)
    assembly = out / "2_assembly" / run_order()[0]
    while process.poll() is None and not any(assembly.glob("**/spades.log")):
        time.sleep(1)
    if process.poll() is not None:
        return ["the run to be killed ended by itself, exit code %s" % process.returncode]
    time.sleep(5)
    os.killpg(process.pid, signal.SIGKILL)
    process.wait()
    print("killed while SPAdes ran for %s" % assembly.name, flush=True)
    return [] if (out / "run_state.jsonl").is_file() else ["the killed run left no run_state.jsonl"]


def read_pairs(read1, read2):
    """A FASTQ pair's read pairs, sorted: host removal's multi-threaded bowtie2 reorders them between runs
    of the same command. Each read stays with its mate, so one lost, changed or wrongly paired shows."""
    files = []
    for path in (read1, read2):
        lines = path.read_text().splitlines()
        files.append(["\n".join(lines[i:i + 4]) for i in range(0, len(lines), 4)])
    return len(files[0]), len(files[1]), sorted(zip(*files))


def deliverables(out):
    """Every result file of a run, with its text: {out} for the output folder, VCF headers left out (they
    hold commands and dates). The trimmed reads are compared as read pairs, in any order."""
    found = {}
    for path in sorted(out.rglob("*")):
        name = str(path.relative_to(out))
        if not path.is_file() or path.suffix not in (".fastq", ".fasta", ".txt", ".gff", ".bed", ".vcf", ".tsv"):
            continue
        # The sample folders of assembly hold its logs and working files; the rest of the logs say when.
        if name.startswith("2_assembly/") and name.count("/") > 1 or path.name.endswith("_logFile.txt") or name == "run_settings.txt":
            continue
        if name.endswith("_nh_tr_2.fastq"):
            continue   # compared with its read 1 file
        if name.endswith("_nh_tr_1.fastq"):
            found[name] = read_pairs(path, path.with_name(path.name[:-len("1.fastq")] + "2.fastq"))
            continue
        text = path.read_text().replace(str(out), "{out}")
        if path.suffix == ".vcf":
            text = "".join(line for line in text.splitlines(True) if not line.startswith("##"))
        found[name] = text
    return found


def check_resumed(whole, resumed):
    """The run that was killed and resumed against the one that wasn't."""
    problems = []
    a, b = deliverables(whole), deliverables(resumed)
    problems += ["resumed: no %s" % name for name in sorted(set(a) - set(b))]
    problems += ["resumed: %s, which the uninterrupted run hasn't" % name for name in sorted(set(b) - set(a))]
    problems += ["resumed: %s differs from the uninterrupted run's" % name for name in sorted(set(a) & set(b)) if a[name] != b[name]]
    events = [json.loads(line) for line in (resumed / "run_state.jsonl").read_text().splitlines()]
    runs = sum(e["event"] == "run" for e in events)
    stages = [(e["sample"], e["stage"]) for e in events if e["event"] == "stage"]
    want = [(s, stage) for s in run_order() for stage in STAGES]
    if runs != 2 or stages != want:
        problems.append("resumed: its record has %d starts and the stages %s" % (runs, stages))
    print("resumed   : %d result files compared with the uninterrupted run's" % len(a))
    return problems


def check_cleared_by_name(out):
    """Every file in a stage folder is one --resume would clear by name for its sample (or a batch's own):
    a file a stage starts to write must be added to fullpipeline.stage_files."""
    sys.path.insert(0, str(REPO / "src" / "scripts" / "utils"))
    import fullpipeline
    settings = fullpipeline.RunSettings(reads_dir="", out_dir=str(out), host_index="x", installation_directory=str(REPO) + "/")
    known = {path for stage in STAGES for s in SAMPLES for path in fullpipeline.stage_files(stage, s, settings)}
    known |= {fullpipeline.stage_dir(settings, stage) + "/" + name for stage in STAGES
              for name in ("batch_summary.txt", "summaryTable.txt")}
    return ["%s isn't in fullpipeline.stage_files, so --resume wouldn't clear it" % path.relative_to(out)
            for stage in STAGES for path in sorted(Path(fullpipeline.stage_dir(settings, stage)).iterdir())
            if str(path) not in known]


def check_table(out):
    """run_table.tsv (#425): a row per sample, every stage's result there, with figures from the real files
    (annotation has none), and every log named."""
    path = out / "run_table.tsv"
    if not path.is_file():
        return ["no run_table.tsv"]
    header, *rows = [line.split("\t") for line in path.read_text().splitlines()]
    want = ["sample"] + list(STAGES) + [stage + " log" for stage in STAGES]
    if header != want or [row[0] for row in rows] != run_order():
        return ["run_table.tsv has the columns %s and the samples %s" % (header, [row[0] for row in rows])]
    problems = []
    for row in rows:
        cells = dict(zip(header, row))
        problems += ["run_table.tsv: %s %s has no figures: %r" % (row[0], stage, cells[stage])
                     for stage in STAGES if stage != "annotation" and not cells[stage].endswith("]")]
        problems += ["run_table.tsv: %s %s: no log %r" % (row[0], stage, cells[stage + " log"])
                     for stage in STAGES if not (cells[stage + " log"] and (out / cells[stage + " log"]).is_file())]
    return problems


def check_run(code, out):
    problems = [] if code == 0 else ["exit code %d, expected 0" % code]
    summary = out / "run_summary.tsv"
    if not summary.is_file():
        return problems + ["no run_summary.tsv"]
    lines = summary.read_text().splitlines()
    if not lines or not lines[0].startswith("# host reads removed: yes"):
        problems.append("run_summary.tsv doesn't say host reads were removed: %r" % (lines[:1],))
    rows = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    want = [(s, stage) for s in run_order() for stage in STAGES]
    if [tuple(r[:2]) for r in rows] != want:
        problems.append("run_summary.tsv rows are %s, expected %s" % ([tuple(r[:2]) for r in rows], want))
    problems += ["%s %s: %s" % tuple(r) for r in rows if len(r) == 3 and not (r[2] == "ok" or r[2].startswith("warnings"))]
    problems += check_table(out)
    if not (out / "run_settings.txt").is_file():
        problems.append("no run_settings.txt")
    scratch = sorted(str(p.relative_to(out)) for p in out.rglob(".scratch_*"))
    if scratch:
        problems.append("scratch folders left: %s" % ", ".join(scratch))
    return problems


def check_filtering(folder):
    path = folder / "summaryTable.txt"
    if not path.is_file():
        return ["1_readsFiltering: no summaryTable.txt"]
    table = smoke_readsfiltering.read_summary(path)
    if sorted(table) != sorted(SAMPLES):
        return ["1_readsFiltering: summary columns are %s" % sorted(table)]
    problems = []
    for s in SAMPLES:
        t = table[s]
        counts = [t.get(r) for r in smoke_readsfiltering.COUNT_ROWS]
        if any(not isinstance(c, float) for c in counts):
            problems.append("%s: missing read counts %s" % (s, counts))
        elif any(b > a for a, b in zip(counts, counts[1:])):
            problems.append("%s: read counts increase from step to step: %s" % (s, counts))
        covered = t.get("Number of bases covered by original reads")
        if not isinstance(covered, float) or 100.0 * covered / smoke_readsfiltering.MERLIN_LENGTH < smoke_readsfiltering.MIN_BREADTH_PCT:
            problems.append("%s: original reads covered %s of Merlin's bases" % (s, covered))
        mapping = t.get("Percentage Original reads mapping to Merlin")
        if not isinstance(mapping, float) or mapping < smoke_readsfiltering.MIN_MAPPING_PCT:
            problems.append("%s: %s%% of original reads mapping to Merlin" % (s, mapping))
        for mate in (1, 2):
            for code in (FILTERED, FILTERED + "_dd"):
                if not (folder / ("%s%s_%d.fastq" % (s, code, mate))).is_file():
                    problems.append("%s: no %s%s_%d.fastq" % (s, s, code, mate))
    return ["1_readsFiltering: " + p for p in problems]


def check_assembly(folder):
    problems = []
    for s in SAMPLES:
        genome = folder / ("%s_genome.fasta" % s)
        if not genome.is_file():
            problems.append("%s: no genome" % s)
            continue
        seq = smoke_assembly.read_fasta_seq(genome)
        problems += ["%s: %s" % (s, p) for p in smoke_assembly.check_plausible(seq)]
        problems += ["%s: %s" % (s, p) for p in smoke_assembly.check_low_coverage(folder, seq, sample=s)[0]]
    return ["2_assembly: " + p for p in problems]


def check_genotyping(folder):
    problems = []
    for s, check in (("merlin", smoke_genotyping.check_merlin_sample),
                     ("merlinVar", smoke_genotyping.check_variant_sample)):
        card = folder / ("%s%s_1_IDCard.txt" % (s, FILTERED))
        if not card.is_file():
            problems.append("%s: no %s" % (s, card.name))
            continue
        problems += check(smoke_genotyping.read_idcard(card))
    return ["3_genotyping: " + p for p in problems]


def check_annotation(folder):
    problems = []
    for s in SAMPLES:
        problems += smoke_annotation.check_annotation(folder, "%s_genome.fasta" % s)
    return ["4_annotation: " + p for p in problems]


def _first_record(fasta):
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            return line[1:].split()[0]
    return None


def in_repeat(genome, pos):
    """Whether the 1-based position lies in a repeat: its left or right REPEAT_FLANK bp occur again
    in the genome, on either strand: HCMV's terminal and internal repeats. On #234's first CI run all
    10 of merlinVar's calls against its own genome (71-97%) were in them; merlin had none. They are
    expected: merlinVar's repeat copies differ, and the consensus doesn't keep them apart (#278)."""
    genome = genome.upper()
    reverse = genome.translate(_COMPLEMENT)[::-1]
    i = pos - 1
    for probe in (genome[max(0, i - REPEAT_FLANK):i], genome[i + 1:i + 1 + REPEAT_FLANK]):
        if len(probe) < REPEAT_FLANK:
            continue
        if genome.count(probe) + reverse.count(probe) > 1:
            return True
    return False


def split_by_repeats(calls, genome):
    """(the calls outside the genome's repeats, those in them)."""
    repeats = {c for c in calls if in_repeat(genome, c[0])}
    return set(calls) - repeats, repeats


def check_snp_calling(folder, assembly, annotation):
    problems = []
    for s in SAMPLES:
        sample_dir, name = folder / s, s + FILTERED
        vcf = sample_dir / (name + "_SNPs.vcf")
        if not vcf.is_file():
            problems.append("%s: no %s" % (s, vcf.name))
            continue
        genome = assembly / ("%s_genome.fasta" % s)
        contigs = {line.split("\t")[0] for line in vcf.read_text().splitlines() if line and not line.startswith("#")}
        record = _first_record(genome) if genome.is_file() else None
        if contigs and contigs != {record}:
            problems.append("%s: the VCF's contigs are %s, not its own genome's record %s" % (s, sorted(contigs), record))
        log = sample_dir / (name + "_tools.log")   # every command, with its arguments
        log_text = log.read_text() if log.is_file() else ""
        for used in (genome, annotation / ("%s_genome.fasta_annotation.gff" % s)):
            if str(used) not in log_text:
                problems.append("%s: its tools.log doesn't name %s" % (s, used))
        # No tool gets the CDS file: the pipeline checks the other two against it and logs that (#330)
        log = sample_dir / (name + "_logFile.txt")
        cds = annotation / ("%s_genome.fasta_cds.fasta" % s)
        if " genes match their sequence in %s" % cds not in (log.read_text() if log.is_file() else ""):
            problems.append("%s: its logFile.txt doesn't say how many genes match %s" % (s, cds))
        calls = smoke_snpcalling.passing_snvs(vcf)
        unique, repeats = split_by_repeats(calls, smoke_assembly.read_fasta_seq(genome)) if genome.is_file() else (calls, set())
        if repeats:
            print("%s: %d passing SNVs in the genome's repeats, not counted: %s"
                  % (s, len(repeats), ", ".join(str(c[0]) for c in sorted(repeats))))
        if len(unique) > MAX_OWN_REFERENCE_SNVS:
            problems.append("%s: %d passing SNVs outside the repeats against its own genome (expected <= %d): %s"
                            % (s, len(unique), MAX_OWN_REFERENCE_SNVS, ", ".join(str(c[0]) for c in sorted(unique))))
        problems += ["%s: %s" % (s, p) for p in smoke_snpcalling.check_snp_table(
            sample_dir / (name + "_snpTable.txt"), sample_dir / (name + "_SNPs.vcf_snpEffect.txt"), name)]
    return ["5_snpCalling: " + p for p in problems]


def check_all(code, out):
    return (check_run(code, out) + check_cleared_by_name(out) + check_filtering(out / "1_readsFiltering") + check_assembly(out / "2_assembly")
            + check_genotyping(out / "3_genotyping") + check_annotation(out / "4_annotation")
            + check_snp_calling(out / "5_snpCalling", out / "2_assembly", out / "4_annotation"))


def main(argv=None):
    import argparse
    import tempfile
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run-dir", type=Path, default=None, help="default: a fresh folder under tests/_results")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--memory-gb", type=int, default=8)
    p.add_argument("--resume", action="store_true",
                   help="also kill a second run during its first assembly, resume it, and compare the two (#236)")
    p.add_argument("--outputs", type=Path, default=None,
                   help="check the results folder of an earlier run instead of running again (exit code taken as 0)")
    args = p.parse_args(argv)
    if args.outputs:
        code, out = 0, args.outputs.resolve()
    else:
        (REPO / "tests" / "_results").mkdir(parents=True, exist_ok=True)
        base = (args.run_dir.resolve() if args.run_dir else
                Path(tempfile.mkdtemp(prefix="smoke_pipeline_%s_" % time.strftime("%Y%m%d_%H%M%S"),
                                      dir=str(REPO / "tests" / "_results"))))
        print("run dir   : %s" % base, flush=True)
        command, out = prepare(base, args.threads, args.memory_gb), base / "results"
        code = run(command, out)
    problems = check_all(code, out)
    if args.resume and not args.outputs:
        resumed = base / "resumed"
        killed = kill_during_assembly(command, resumed)
        problems += killed or (["resumed: " + p for p in check_all(run(command + ["--resume"], resumed), resumed)]
                               + check_resumed(out, resumed))
    print("pipeline  : %s" % ("every sample completed every stage, and every stage's checks pass"
                              if not problems else "FAILED"))
    for line in problems:
        print("  - " + line)
    return int(bool(problems))


if __name__ == "__main__":
    sys.exit(main())
