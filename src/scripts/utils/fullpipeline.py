"""The whole GRACy suite in one command (#234): a folder of FASTQ pairs through reads filtering,
assembly, genotyping, annotation and SNP calling, sample by sample.

Every input is checked before anything runs (check_inputs). Each sample then goes through the five
stages in turn, each through its pipeline's `<x>_one` (ADR-0007; the windows' batches use the same), and
each stage's outputs go to its own folder, which reads as that stage's window would have written it:

    <out>/run_settings.txt      every value used, the GRACy commit, the env locks, the command line
    <out>/run_state.jsonl       the run record (runrecord.py): what each sample's stage did, and from what
    <out>/run_summary.tsv       the same for reading, rewritten as each sample finishes each stage
    <out>/run_table.tsv         the same with key figures, as a row per sample and a column per stage (#425)
    <out>/1_readsFiltering/  2_assembly/  3_genotyping/  4_annotation/  5_snpCalling/<sample>/

A stage that fails skips the stages that need it, for that sample only (NEEDS); the other samples, and
its stages that don't need it, carry on.

A run that was stopped, or had failures, is carried on with `resume` (#236, ADR-0011): stages the record
has as finished are kept, and the rest run again whole, the earlier attempt's files deleted first
(stage_files). It is refused if it would mix settings, inputs or (unless allowed) versions of GRACy.
Nothing here imports Qt.
"""

import dataclasses
import os
import shutil
import sys
import time
import traceback
from dataclasses import dataclass

import annotationpipeline
import assemblyconf
import assemblypipeline
import batch
import genotypingpipeline
import lowcoverage
import pathcheck
import readpairs
import readsfilteringpipeline
import runfigures
import runlock
import runrecord
import scratchfolder
import snpcallingpipeline
from toolpath import ensure_tool_path

FASTQ = (".fastq", ".fq")


@dataclass(frozen=True)
class RunSettings:
    """What one run takes: where the reads are, where everything goes, and the few choices a run makes
    (the rest are the windows' defaults for a full run, decided on #234)."""
    reads_dir: str
    out_dir: str
    host_index: object             # a bowtie2 index prefix, or None: host reads not removed
    installation_directory: str    # ends with "/": the pipelines build paths by concatenation
    threads: int = 8               # every stage
    memory_gb: int = 16            # assembly (SPAdes, read normalisation)
    adapter1: str = ""             # reads filtering: "" lets trim_galore detect the adapters
    adapter2: str = ""
    poly_g: str = "auto"           # reads filtering's poly-G trimming: auto (decided per sample), on or off (#417)
    assembly_template: str = assemblyconf.DEFAULT_TEMPLATE   # the assembly settings every conf copies
    genotyping_db: object = None   # the k-mer database; None: the bundled one

    def genotyping_db_path(self):
        if self.genotyping_db is not None:
            return self.genotyping_db
        return os.path.join(self.installation_directory, "src", "scripts", "genotyping", "kmerDB",
                            "mainDB_seqs_filtered.txt")

    def filtered_suffix(self):
        """What reads filtering appends to a sample's name: host reads removed (_nh), trimmed (_tr)."""
        return ("_nh" if self.host_index is not None else "") + "_tr"


# The stages, in the order a sample runs through them, and their folders in the output folder.
FILTERING, ASSEMBLY, GENOTYPING, ANNOTATION, SNP_CALLING = STAGES = (
    "reads filtering", "assembly", "genotyping", "annotation", "SNP calling")
FOLDERS = {FILTERING: "1_readsFiltering", ASSEMBLY: "2_assembly", GENOTYPING: "3_genotyping",
           ANNOTATION: "4_annotation", SNP_CALLING: "5_snpCalling"}


# What each stage needs to have completed for the same sample first (a failure skips what needs it).
NEEDS = {FILTERING: (), ASSEMBLY: (FILTERING,), GENOTYPING: (FILTERING,), ANNOTATION: (FILTERING, ASSEMBLY),
         SNP_CALLING: (FILTERING, ASSEMBLY, ANNOTATION)}
# What a completed stage puts on the Sample for the stages after it, and which of those each stage reads.
MAKES = {FILTERING: ("filtered", "deduplicated"), ASSEMBLY: ("genome",), GENOTYPING: (), ANNOTATION: ("gff", "cds"),
         SNP_CALLING: ()}
USES = {FILTERING: (), ASSEMBLY: ("filtered", "deduplicated"), GENOTYPING: ("filtered",), ANNOTATION: ("genome",),
        SNP_CALLING: ("filtered", "genome", "gff", "cds")}
SCRATCH = {FILTERING: "readsfiltering", ASSEMBLY: "assembly", GENOTYPING: "genotyping",
           ANNOTATION: "annotation", SNP_CALLING: "snpcalling"}
SUMMARY_NAME = "run_summary.tsv"
TABLE_NAME = "run_table.tsv"
SETTINGS_NAME = "run_settings.txt"
ENVS = ("app", "current", "tools", "spades", "lofreq", "legacy")


def stage_dir(settings, stage, sample=None):
    """A stage's batch folder in the output folder. SNP calling has one per sample (each sample is its
    own reference, so its own batch)."""
    folder = os.path.join(os.path.abspath(settings.out_dir), FOLDERS[stage])
    if stage == SNP_CALLING and sample is not None:
        folder = os.path.join(folder, sample)
    return folder


class Skip(Exception):
    """A stage had nothing to work on for this sample (e.g. assembly delivered no genome): it is
    skipped, with this reason, and so are the stages that need it."""


@dataclass
class Sample:
    """One sample on its way through the stages: its reads, then what each stage gives the next."""
    name: str
    read1: str
    read2: str
    filtered: object = None        # (read 1, read 2) after host removal and trimming
    deduplicated: object = None    # the same, deduplicated
    statistics: object = None      # its column of reads filtering's summaryTable.txt
    genome: object = None          # the genome assembly delivered
    gff: object = None             # its annotation
    cds: object = None
    no_reads: object = None        # why the stages after reads filtering have nothing to work on (#289)


@dataclass
class RunResult:
    problems: list                 # the inputs' problems: with any, nothing ran
    rows: list                     # (sample, stage, result text), in the order they finished
    exit_code: int                 # 0: every sample completed every stage it had reads for (warnings allowed)


def filtering_settings(settings, scratch_dir):
    """Reads filtering's settings for a full run (#234): trimming, deduplication and the Merlin
    alignment on, recoding off, host removal with the given index (the pipeline takes its
    .rev.1.bt2 path, as the window's picker gives it, and strips the suffix; bowtie2 finds a .bt2l)."""
    host = settings.host_index
    return readsfilteringpipeline.RunSettings(
        threads=settings.threads, batch_dir=stage_dir(settings, FILTERING), host_removal=host is not None,
        name_recoding=False, trimming=True, deduplication=True, merlin_alignment=True,
        installation_directory=settings.installation_directory, scratch_dir=scratch_dir,
        adapter1=settings.adapter1, adapter2=settings.adapter2, poly_g=settings.poly_g,
        bowtie_index=(host + ".rev.1.bt2") if host is not None else "")


def _fastq_files(reads_dir, done=()):
    """The reads folder's FASTQ files (by name; not its subfolders): (uncompressed, gzipped), sorted.
    Those named in `done` are left out, gzipped since or not."""
    plain, gz = [], []
    for name in sorted(os.listdir(reads_dir)):
        path = os.path.join(reads_dir, name)
        if not os.path.isfile(path) or name in done or (name.endswith(".gz") and name[:-3] in done):
            continue
        if name.endswith(FASTQ):
            plain.append(path)
        elif name.endswith(tuple(ext + ".gz" for ext in FASTQ)):
            gz.append(path)
    return plain, gz


def read_pairs(reads_dir):
    """The run's samples: [(name, read 1, read 2)], in read-1 order, paired by readpairs.pair_reads.
    The name is the pair's prefix, as reads filtering names its outputs."""
    plain, _ = _fastq_files(reads_dir)
    pairs, _ = readpairs.pair_reads(plain)
    return [(readpairs.get_prefix(one), one, two) for one, two in pairs]


def _filtered_already(record):
    """Sample name -> its reads, [[file name, size], ...], for the samples whose reads filtering is kept:
    nothing else reads those files, which may be gone or gzipped since."""
    return {name: event["reads"] for name, event in record.kept(FILTERING).items()} if record is not None else {}


def _samples(settings, record=None):
    """read_pairs, with the samples `record` has filtered already, in the order one run would have them."""
    done = _filtered_already(record)
    pairs = [(name, *(os.path.join(settings.reads_dir, file) for file, _ in reads)) for name, reads in done.items()]
    if os.path.isdir(settings.reads_dir):
        plain, _ = _fastq_files(settings.reads_dir, {file for reads in done.values() for file, _ in reads})
        pairs += [(readpairs.get_prefix(one), one, two) for one, two in readpairs.pair_reads(plain)[0]]
    return sorted(pairs, key=lambda sample: sample[1])


def _holds_something(out_dir):
    """Whether the output folder holds anything but a lock file (a run can end before it records anything)."""
    return os.path.isdir(out_dir) and any(name != runlock.NAME for name in os.listdir(out_dir))


def check_inputs(settings, record=None):
    """Every problem with a run's inputs, one line each (none: good to run). `record` is the run being
    carried on, if any. Writes nothing."""
    problems = []
    reads = settings.reads_dir
    if not os.path.isdir(reads):
        if record is None:   # else its samples are missed one by one (_Run.problems)
            problems.append("%s: no such folder" % reads)
    else:
        plain, gz = _fastq_files(reads, {file for pair in _filtered_already(record).values() for file, _ in pair})
        pairs, found = readpairs.pair_reads(plain)
        problems += found
        problems += ["%s: gzipped (GRACy takes uncompressed reads: decompress first)" % path for path in gz]
        if not pairs and not found and not gz and record is None:
            problems.append("%s: no FASTQ pairs" % reads)
    if settings.host_index is not None:
        prefix = settings.host_index
        if not any(all(os.path.isfile(prefix + end + ext) for end in (".1", ".rev.1")) for ext in (".bt2", ".bt2l")):
            problems.append("%s: no bowtie2 index (needs %s.1.bt2 and %s.rev.1.bt2, or the .bt2l pair)"
                            % (prefix, prefix, prefix))
    if not os.path.isfile(settings.genotyping_db_path()):
        problems.append("%s: no such genotyping database" % settings.genotyping_db_path())
    samples = _samples(settings, record)
    # Reads filtering's own checks (the adapters), on the settings the run will use. A resumed run's
    # folder holds filtered reads already, kept or cleared first, so they aren't in the way.
    fsettings = filtering_settings(settings, scratch_dir="")
    if record is not None:
        fsettings = dataclasses.replace(fsettings, batch_dir=os.path.join(fsettings.batch_dir, "new"))
    problems += [p.text for p in readsfilteringpipeline.check_inputs(
        [(one, two) for _, one, two in samples], fsettings) if samples]
    # The assembly confs, planned for the deduplicated reads filtering will write: the template's
    # settings, and every sample's name as a Project_name.
    if samples:
        filtered = [os.path.join(stage_dir(settings, FILTERING), name + settings.filtered_suffix() + "_dd" + mate)
                    for name, _, _ in samples for mate in ("_1.fastq", "_2.fastq")]
        planned = assemblyconf.plan_confs(filtered, template=settings.assembly_template,
                                          out=stage_dir(settings, ASSEMBLY)).problems
        planned = [p for p in planned if p != pathcheck.folder_problem(stage_dir(settings, ASSEMBLY),
                                                                       pathcheck.ASSEMBLY)]   # reported below
        for problem in planned:   # about a file reads filtering hasn't written: name the user's own (#284)
            for path, own in zip(filtered, [read for _, one, two in samples for read in (one, two)]):
                problem = problem.replace(path, own)
            if record is None or not problem.endswith(": already exists (never overwritten)"):
                problems.append(problem)   # a resumed run clears an earlier attempt's conf itself
    out = settings.out_dir
    # Assembly's list is the longest, and has everything annotation's does (#284).
    bad_folder = pathcheck.folder_problem(out, pathcheck.ASSEMBLY)
    if bad_folder:
        problems.append(bad_folder)
    if record is None and os.path.exists(out) and (not os.path.isdir(out) or _holds_something(out)):
        problems.append("%s: not empty (a run never overwrites; choose a new folder)" % out)
    return problems


def result_text(result):
    """A stage's outcome for run_summary.tsv."""
    if not result.ok:
        where = " in %s" % result.stage if result.stage else ""
        return "FAILED (%s%s)" % (result.reason, where)
    if result.warnings:
        return "warnings (%s)" % "; ".join(result.warnings)
    return "ok"


def _version(settings):
    return runrecord.gracy_version(settings.installation_directory, ENVS)


# What each poly-G setting means, for run_settings.txt (#417).
POLY_G_TEXT = {"auto": "decided per sample, see each sample's log", "on": "on for every sample",
               "off": "off for every sample"}


def write_run_settings(settings, command_line):
    """run_settings.txt: the command line, every value used, the GRACy commit and each env's lock."""
    lines = ["command line: %s" % command_line, "GRACy commit: %s" % runrecord.commit_text(_version(settings))]
    lines += ["%s: %s" % (key, value) for key, value in dataclasses.asdict(settings).items()]
    lines += ["genotyping database: %s" % settings.genotyping_db_path(),
              "reads filtering: host removal %s, trimming (poly-G tails: %s), deduplication and Merlin alignment on, "
              "recoding off" % ("on" if settings.host_index is not None else "off", POLY_G_TEXT[settings.poly_g]),
              "genotyping: minimum reads %d, minimum genotype share %s" % (GENOTYPING_MIN_READS, GENOTYPING_MIN_SHARE),
              "SNP calling: base quality %d, deduplication on; each sample's own genome and annotation"
              % SNP_BASE_QUALITY, ""]
    for env in ENVS:
        lock = os.path.join(settings.installation_directory, "envs", env + ".lock")
        try:
            with open(lock) as fh:
                text = fh.read()
        except OSError:
            text = "(not found)\n"
        lines.append("--- envs/%s.lock ---\n%s" % (env, text))
    with open(os.path.join(settings.out_dir, SETTINGS_NAME), "w") as fh:
        fh.write("\n".join(lines))


def _what_decides_results(settings):
    """The settings a resumed run must share with the run (threads and memory don't change results)."""
    host = settings.host_index
    if host is not None:
        host = {"path": os.path.abspath(host), "sizes": [
            os.path.getsize(host + end) if os.path.isfile(host + end) else None
            for end in (".1.bt2", ".rev.1.bt2", ".1.bt2l", ".rev.1.bt2l")]}
    return {"host index": host, "adapters": [settings.adapter1, settings.adapter2], "poly-G trimming": settings.poly_g,
            "genotyping database": runrecord.digest(settings.genotyping_db_path()),
            "assembly template": runrecord.digest(settings.assembly_template)}


def _settings_problems(old, settings):
    """What differs from `old`, the _what_decides_results of the run being resumed."""
    new = _what_decides_results(settings)
    problems = []

    def host_text(host):
        return host["path"] if host is not None else "none: --no-host-removal"

    def adapters_text(adapters):
        return " and ".join(adapters) if any(adapters) else "detected"
    if old["host index"] != new["host index"]:
        before, now = host_text(old["host index"]), host_text(new["host index"])
        problems.append("host index differs from the run being resumed (%s; now %s)"
                        % (before, now if now != before else "the files there have changed"))
    if old["adapters"] != new["adapters"]:
        problems.append("adapters differ from the run being resumed (%s; now %s)"
                        % (adapters_text(old["adapters"]), adapters_text(new["adapters"])))
    if old.get("poly-G trimming", "off") != new["poly-G trimming"]:
        if "poly-G trimming" in old:
            problems.append("poly-G trimming differs from the run being resumed (%s; now %s)"
                            % (old["poly-G trimming"], new["poly-G trimming"]))
        else:   # a run started before #417 passed --no_poly_g for every sample
            problems.append("poly-G trimming differs from the run being resumed (off: it was started before the "
                            "setting, with poly-G trimming off; now %s). Add --poly-g off to carry it on"
                            % new["poly-G trimming"])
    for what, path in (("genotyping database", settings.genotyping_db_path()),
                       ("assembly template", settings.assembly_template)):
        if new[what] is not None and old[what] != new[what]:   # None: can't be read, which check_inputs says
            problems.append("the contents of the %s (%s) differ from the run being resumed" % (what, path))
    return problems


def _add_to_run_settings(settings, runs):
    """run_settings.txt, below what the run started with: what a resume used."""
    lines = ["", "--- resumed %s ---" % runs[-1]["started"], "command line: %s" % runs[-1]["command line"],
             "GRACy commit: %s" % runrecord.commit_text(runs[-1]["version"])]
    lines += ["%s: %s" % (key, getattr(settings, key)) for key in ("reads_dir", "threads", "memory_gb")]
    changes = runrecord.version_changes(runs[-2]["version"], runs[-1]["version"])
    if changes:
        lines.append("changed since the run was last started: %s" % changes)
    with open(os.path.join(settings.out_dir, SETTINGS_NAME), "a") as fh:
        fh.write("\n".join(lines) + "\n")


def files_of(value):
    """The paths in one of a Sample's attributes: a pair, one path or None."""
    if value is None:
        return ()
    return (value,) if isinstance(value, str) else tuple(value)


def stage_files(stage, name, settings):
    """Everything a stage can leave for one sample, by exact name: never by pattern, as s1* would take
    s10's files too (#287). A folder stands for all that's in it."""
    folder = stage_dir(settings, stage)
    filtered = name + settings.filtered_suffix()
    if stage == FILTERING:
        names = [base + end for base in (filtered, filtered + "_dd") for end in ("_1.fastq", "_2.fastq")]
        names += [base + "_covPlot." + kind for base in (name, filtered, filtered + "_dd")
                  for kind in ("png", "pdf", "eps", "svg")]
        names += [name + end for end in ("_logFile.txt", "_tools.log", "_FAILED")]
    elif stage == ASSEMBLY:
        genome = name + "_genome.fasta"
        names = [name, name + ".conf", genome] + [os.path.basename(p) for p in lowcoverage.output_paths(genome)]
    elif stage == GENOTYPING:
        names = [filtered + "_1" + end for end in ("_IDCard.txt", "_logFile.txt", "_tools.log", "_FAILED")]
    elif stage == ANNOTATION:
        names = [name + "_genome.fasta" + end for end in (
            "_annotation.gff", "_annotationWarnings.txt", "_cds.fasta", "_proteins.fasta", "_logFile.txt",
            "_tools.log", "_FAILED")]
    else:
        names = [name]   # its own folder
    return [os.path.join(folder, entry) for entry in names]


def log_path(stage, name, settings):
    """The log a stage writes for one sample."""
    filtered = name + settings.filtered_suffix()
    return os.path.join(stage_dir(settings, stage, name), {
        FILTERING: name + "_logFile.txt",
        ASSEMBLY: os.path.join(name, "logFile.log"),
        GENOTYPING: filtered + "_1_logFile.txt",
        ANNOTATION: name + "_genome.fasta_logFile.txt",
        SNP_CALLING: filtered + "_logFile.txt"}[stage])


def _figures(stage, sample, settings):
    """A completed stage's key figures for run_table.tsv, or "" if they can't be read: the table is for
    reading, so whatever is wrong with a figure never stops a run."""
    folder = stage_dir(settings, stage, sample.name)
    filtered = os.path.join(folder, sample.name + settings.filtered_suffix())
    try:
        if stage == FILTERING and sample.statistics is not None:
            labels, _ = readsfilteringpipeline._statistics_rows(filtering_settings(settings, scratch_dir=""))
            return runfigures.reads_filtering(dict(zip(labels, sample.statistics)))
        if stage == ASSEMBLY and sample.genome is not None:
            return runfigures.assembly(sample.genome)
        if stage == GENOTYPING:
            return runfigures.genotyping(filtered + "_1_IDCard.txt", log_path(stage, sample.name, settings))
        if stage == SNP_CALLING:
            return runfigures.snp_calling(filtered + "_SNPs.vcf")
    except Exception:
        pass
    return ""


def _remove(path):
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    elif os.path.lexists(path):
        os.remove(path)


def _remove_scratch(settings):
    """The scratch folders a killed run left in its stage folders (nothing else removes them)."""
    folders = [stage_dir(settings, stage) for stage in STAGES]
    snps = folders[-1]
    folders += [os.path.join(snps, name) for name in (os.listdir(snps) if os.path.isdir(snps) else [])]
    for folder in folders:
        for name in os.listdir(folder) if os.path.isdir(folder) else []:
            if name.startswith(".scratch_"):
                _remove(os.path.join(folder, name))


def _run_stage(stage, run, sample, settings, log):
    """One stage for one sample, in a fresh scratch folder inside its batch folder: its result, or
    None with the skip reason."""
    folder = stage_dir(settings, stage, sample.name)
    here = os.getcwd()
    try:
        with scratchfolder.fresh(folder, SCRATCH[stage]) as scratch:
            return run(sample, settings, folder, scratch, log), None
    except Skip as skip:
        return None, str(skip)
    except Exception as exc:   # a fault in the runner's own glue: that sample's stage fails, the run goes on
        log("\n%s: %s raised:\n%s" % (sample.name, stage, traceback.format_exc().rstrip("\n")))
        return batch.SampleResult(sample.name, ok=False, reason=batch.short_reason(exc)), None
    finally:
        os.chdir(here)


class _Run:
    """One run, new or resumed: its samples, its record, and the files made from the record."""

    def __init__(self, settings, record, stages, log):
        self.settings, self.record, self.log = settings, record, log
        self.stages = STAGE_FUNCTIONS if stages is None else stages
        self.version = _version(settings)
        self.samples = [Sample(name, one, two) for name, one, two in _samples(settings, record)]
        for sample in self.samples:
            self._restore(sample)
        self._figures = {}     # (sample name, stage) -> its figures, read once for run_table.tsv
        self.made_again = []   # (sample name, stage): kept, but some of what it made is gone and needed
        self.passes = self._plan()

    def problems(self, allow_version_change):
        """Why the run in the record can't be carried on like this, one line each."""
        problems = _settings_problems(self.record.runs[0]["settings"], self.settings)
        for name, reads in _filtered_already(self.record).items():
            for file, size in reads:
                path = os.path.join(self.settings.reads_dir, file)
                if os.path.isfile(path) and os.path.getsize(path) != size:
                    problems.append("%s: its size has changed since %s's results were made from it (%d bytes, now %d)"
                                    % (path, name, size, os.path.getsize(path)))
        gone = self.known - {sample.name for sample in self.samples}
        gone |= {sample.name for sample in self.samples if any(FILTERING in todo[sample.name] for todo in self.passes)
                 and not (os.path.isfile(sample.read1) and os.path.isfile(sample.read2))}
        problems += ["%s: its reads are no longer in %s, so it can't be finished" % (name, self.settings.reads_dir)
                     for name in sorted(gone)]
        changes = runrecord.version_changes(self.record.runs[-1]["version"], self.version)
        if changes and self.anything_left() and not allow_version_change:
            problems.append("GRACy has changed since the run being resumed: %s (add --allow-version-change to carry "
                            "on with both versions)" % changes)
        return problems

    @property
    def known(self):
        """The names of every sample the run has had."""
        return {name for run in self.record.runs for name in run["samples"]}

    def anything_left(self):
        return any(stages for todo in self.passes for stages in todo.values())

    def start(self, command_line):
        """Record that the run starts, or is resumed, and say what is left of it."""
        resumed, new = bool(self.record.runs), [s.name for s in self.samples if s.name not in self.known]
        self.record.add({"event": "run", "number": len(self.record.runs) + 1, "command line": command_line,
                         "started": time.strftime("%Y-%m-%d %H:%M:%S"), "version": self.version,
                         "threads": self.settings.threads, "memory_gb": self.settings.memory_gb,
                         "settings": _what_decides_results(self.settings), "samples": [s.name for s in self.samples]})
        if not resumed:
            return write_run_settings(self.settings, command_line)
        _add_to_run_settings(self.settings, self.record.runs)
        kept = sum(self._status(sample, stage) == "done" and not any(stage in todo[sample.name] for todo in self.passes)
                   for sample in self.samples for stage in STAGES)
        lines = ["Resuming the run in %s: %d finished stages kept." % (self.settings.out_dir, kept)]
        for title, todo in zip(("To run", "Then the failed stages again, and those waiting for them"), self.passes):
            left = ["%s (%s)" % (name, ", ".join(stages)) for name, stages in todo.items() if stages]
            lines += ["%s: %s" % (title, "; ".join(left))] if left else []
        lines += ["New in %s: %s" % (self.settings.reads_dir, ", ".join(new))] if new else []
        lines += ["%s: %s runs again (some of what it made is gone)" % made for made in self.made_again]
        self.log("\n".join(lines))

    def _status(self, sample, stage):
        """"done", "FAILED", "skipped", or None: never finished."""
        event = self.record.latest(sample.name, stage)
        return event["status"] if event else None

    def _restore(self, sample):
        """Put on the sample what its kept stages made."""
        for stage in STAGES:
            event = self.record.latest(sample.name, stage)
            if event is None or event["status"] != "done":
                continue
            for attr, value in event["makes"].items():
                setattr(sample, attr, tuple(map(self.record.absolute, value)) if isinstance(value, list)
                        else self.record.absolute(value))
            if stage == FILTERING:
                sample.statistics, sample.no_reads = event["statistics"], event["result"]["no_reads"]

    def _plan(self):
        """What is left, as two passes of sample name -> stages: the stages that never finished, then those
        that failed and the ones waiting for them, so a failure that repeats can't hold up work that has
        never run."""
        unfinished, failed = {}, {}
        for sample in self.samples:
            left = [stage for stage in STAGES if self._status(sample, stage) != "done"]
            if sample.no_reads is not None:   # nothing to work on: only rows a kill left out
                left = [stage for stage in left if self._status(sample, stage) is None]
            again = {stage for stage in left if self._status(sample, stage) == "FAILED"}
            again |= {stage for stage in left if again.intersection(NEEDS[stage])}
            first = self._with_what_is_gone(sample, {stage for stage in left if stage not in again})
            second = self._with_what_is_gone(sample, again, made=first) - first if again else set()
            unfinished[sample.name] = [stage for stage in STAGES if stage in first]
            failed[sample.name] = [stage for stage in STAGES if stage in second]
        return unfinished, failed

    def _with_what_is_gone(self, sample, todo, made=()):
        """The stages `todo`, and the kept ones that made what they need, if it is gone (`made`: run by
        then). If another version of GRACy made it, the kept stages that used it run again too."""
        todo = set(todo)
        for stage in reversed(STAGES):   # a stage added here is checked in its turn: what it needs comes before
            maker_of = {attr: maker for maker in STAGES for attr in MAKES[maker]}
            for attr in USES[stage] if stage in todo and sample.no_reads is None else ():
                maker = maker_of[attr]
                if (maker in todo or maker in made or self._status(sample, maker) != "done"
                        or all(os.path.isfile(path) for path in files_of(getattr(sample, attr)))):
                    continue
                todo.add(maker)
                self.made_again.append((sample.name, maker))
                number = self.record.latest(sample.name, maker)["run"]
                version = next(run["version"] for run in self.record.runs if run["number"] == number)
                if runrecord.version_changes(version, self.version):
                    todo |= {other for other in STAGES if maker in NEEDS[other]}
                    return self._with_what_is_gone(sample, todo, made)
        return todo

    def run(self):
        for todo in self.passes:
            for sample in self.samples:
                for stage in todo[sample.name]:
                    self._stage(sample, stage)

    def _stage(self, sample, stage):
        """One stage for one sample, recorded as it finishes."""
        if sample.no_reads is not None:   # a result, not a fault: the exit code is unaffected (#289)
            return self._finished(sample, stage, "skipped", "skipped (%s)" % sample.no_reads)
        blocked = [need for need in NEEDS[stage] if self._status(sample, need) != "done"]
        if blocked:
            return self._finished(sample, stage, "skipped",
                                  "skipped (%s %s)" % (blocked[0], self._status(sample, blocked[0])))
        for path in stage_files(stage, sample.name, self.settings):   # an earlier attempt's
            _remove(path)
        for attr in MAKES[stage]:
            setattr(sample, attr, None)
        sizes = [[os.path.basename(path), os.path.getsize(path)] for path in (sample.read1, sample.read2)
                 ] if stage == FILTERING else None
        self.log("\n=== %s: %s ===" % (sample.name, stage))
        result, skipped = _run_stage(stage, self.stages[stage], sample, self.settings, self.log)
        if result is None:
            return self._finished(sample, stage, "skipped", "skipped (%s)" % skipped)
        self._finished(sample, stage, "done" if result.ok else "FAILED", result_text(result), result, sizes)

    def _finished(self, sample, stage, status, text, result=None, sizes=None):
        relative = self.record.relative
        event = {"event": "stage", "sample": sample.name, "stage": stage, "status": status, "text": text,
                 "run": self.record.runs[-1]["number"], "commit": runrecord.commit_text(self.version),
                 "finished": time.strftime("%Y-%m-%d %H:%M:%S")}
        if result is not None:
            event["result"] = dict(vars(result), marker=relative(result.marker), log=relative(result.log),
                                   genome=relative(result.genome))
        if status == "done":
            made = {attr: getattr(sample, attr) for attr in MAKES[stage]}
            for value in made.values():
                for path in files_of(value):
                    if os.path.isfile(path):
                        runrecord.to_disk(path)
            event["makes"] = {attr: relative(value) if value is None or isinstance(value, str)
                              else [relative(path) for path in value] for attr, value in made.items()}
            if stage == FILTERING:
                event["statistics"], event["reads"] = sample.statistics, sizes
        self.record.add(event)
        self._figures.pop((sample.name, stage), None)   # an earlier attempt's
        self.write_run_summary()
        self.write_run_table()

    def rows(self):
        """(sample, stage, result text) for every stage with a result, in the samples' order."""
        events = [self.record.latest(sample.name, stage) for sample in self.samples for stage in STAGES]
        return [(e["sample"], e["stage"], e["text"]) for e in events if e]

    def write_run_summary(self):
        """run_summary.tsv, whole, from the record: replaced in one step, so it's never half written."""
        path = os.path.join(self.settings.out_dir, SUMMARY_NAME)
        host = self.settings.host_index
        with open(path + ".new", "w") as fh:
            fh.write("# host reads removed: %s\n" % ("yes (bowtie2 index %s)" % host if host is not None
                                                     else "no (--no-host-removal)"))
            fh.write("sample\tstage\tresult\n")
            fh.writelines("\t".join(row) + "\n" for row in self.rows())
        os.replace(path + ".new", path)

    def write_run_table(self):
        """run_table.tsv, whole (#425): a row for every sample, with each stage's result and figures, then
        each stage's log. A stage that hasn't finished is an empty cell."""
        path = os.path.join(self.settings.out_dir, TABLE_NAME)
        with open(path + ".new", "w") as fh:
            fh.write("\t".join(["sample", *STAGES, *(stage + " log" for stage in STAGES)]) + "\n")
            for sample in self.samples:
                fh.write("\t".join([sample.name, *(self._cell(sample, stage) for stage in STAGES),
                                    *(self._log_cell(sample, stage) for stage in STAGES)]) + "\n")
        os.replace(path + ".new", path)

    def _cell(self, sample, stage):
        event = self.record.latest(sample.name, stage)
        if event is None:
            return ""
        text = " ".join(event["text"].split())   # a failure's reason can hold line breaks or tabs
        if event["status"] != "done":
            return text
        key = (sample.name, stage)
        if key not in self._figures:
            self._figures[key] = _figures(stage, sample, self.settings)
        return text + (" [%s]" % self._figures[key] if self._figures[key] else "")

    def _log_cell(self, sample, stage):
        path = log_path(stage, sample.name, self.settings)
        finished = self._status(sample, stage) in ("done", "FAILED")
        return self.record.relative(path) if finished and os.path.isfile(path) else ""

    def write_batch_summaries(self):
        """Each stage folder's batch_summary.txt, and reads filtering's summaryTable.txt, for the whole run."""
        absolute = self.record.absolute
        for stage in STAGES:
            results = []
            for sample in self.samples:
                saved = (self.record.latest(sample.name, stage) or {}).get("result")
                if saved:
                    results.append(batch.SampleResult(**dict(
                        saved, marker=absolute(saved["marker"]), log=absolute(saved["log"]),
                        genome=absolute(saved["genome"]))))
                    if stage == SNP_CALLING:   # each sample is its own batch
                        self._write_batch_summary(stage_dir(self.settings, stage, sample.name), results[-1:])
            if results and stage != SNP_CALLING:
                self._write_batch_summary(stage_dir(self.settings, stage), results)
        statistics = {(s.read1, s.read2): s.statistics for s in self.samples if s.statistics is not None}
        if statistics:
            fsettings = filtering_settings(self.settings, scratch_dir="")
            codes = readsfilteringpipeline.read_codes([(s.read1, s.read2) for s in self.samples], fsettings)
            folder = stage_dir(self.settings, FILTERING)
            readsfilteringpipeline.write_summary_table(folder, statistics, codes, fsettings)

    @staticmethod
    def _write_batch_summary(folder, results):
        os.makedirs(folder, exist_ok=True)
        batch.write_summary(folder, results)

    def complete(self):
        """Whether every sample completed every stage it had reads for (warnings allowed)."""
        return all(self._status(sample, stage) == "done" or sample.no_reads is not None
                   for sample in self.samples for stage in STAGES)


def run_all(settings, log=print, stages=None, command_line=None, resume=False,
            allow_version_change=False):
    """Run every sample in settings.reads_dir through the five stages, sample by sample (#234).

    The inputs are checked first: with any problem, nothing runs or is written (RunResult.problems).
    `stages` maps each stage to `run(sample, settings, folder, scratch, log) -> batch.SampleResult`
    (default: the real ones, STAGE_FUNCTIONS); a stage passes what it made to the next through the
    Sample. With `resume`, a run already in the output folder is carried on (#236): the stages its record
    says finished are kept, unless something has changed that could make them wrong (_Run.problems); with
    `allow_version_change`, another version of GRACy may finish it. In a new folder, it just starts one.
    `log` gets one line per call, as every module's messages are and the windows show them: a "\n" inside
    one is spacing, and none ends with one (#399). Gives the caller's working directory back."""
    lock = runlock.RunLock(settings.out_dir)
    try:
        if lock.exists():   # before the record is read: another run may be adding to it
            lock.take(log)
        return _run_all(settings, log, stages, command_line, resume, allow_version_change, lock)
    except runlock.Busy as busy:
        return RunResult([str(busy)], [], 1)
    finally:
        lock.release()


def _absolute(settings):
    """Every path setting made absolute (#354): each stage works in a folder of its own, and a resume may
    start from another folder."""
    paths = {key: os.path.abspath(getattr(settings, key))
             for key in ("reads_dir", "out_dir", "host_index", "genotyping_db", "assembly_template")
             if getattr(settings, key) is not None}
    return dataclasses.replace(settings, **paths)


def _run_all(settings, log, stages, command_line, resume, allow_version_change, lock):
    settings = _absolute(settings)
    record = runrecord.RunRecord(settings.out_dir)
    run = None
    if record.runs and not resume:
        problems = ["%s: holds a run already (add --resume to carry it on, or choose a new folder)" % settings.out_dir]
    elif not record.runs and resume and _holds_something(settings.out_dir):
        problems = ["%s: not empty, and there is no run in it that can be carried on: not a GRACy run, or one "
                    "started by a version before --resume (choose a new folder)" % settings.out_dir]
    else:
        problems = check_inputs(settings, record if record.runs else None)
        if record.runs:
            run = _Run(settings, record, stages, log)
            problems += run.problems(allow_version_change)
    if problems:
        return RunResult(problems, [], 1)
    if run is None:
        run = _Run(settings, record, stages, log)
    if stages is None:
        ensure_tool_path(settings.installation_directory)   # as each *_batch does before its samples
    os.makedirs(settings.out_dir, exist_ok=True)
    lock.take(log)
    if run.anything_left():
        run.start(" ".join(sys.argv) if command_line is None else command_line)
        _remove_scratch(settings)
    run.write_run_summary()
    run.write_run_table()
    run.run()
    run.write_batch_summaries()
    log("\n".join(["\nRun summary (%s):" % os.path.join(settings.out_dir, SUMMARY_NAME)]
                  + ["  %s\t%s\t%s" % row for row in run.rows()]
                  + ["The same with key figures, a row per sample: %s" % os.path.join(settings.out_dir, TABLE_NAME)]))
    return RunResult([], run.rows(), 0 if run.complete() else 1)


# --- The real stages ------------------------------------------------------------------------------

GENOTYPING_MIN_READS = 10        # the window's defaults
GENOTYPING_MIN_SHARE = 0.01
SNP_BASE_QUALITY = 30

# Each takes (sample, settings, folder: the stage's batch folder, scratch: a fresh scratch folder in it,
# log), calls its pipeline's `_one` with a full run's settings, and on success puts what it made on the
# sample for the next stage.

def _filtering(sample, settings, folder, scratch, log):
    fsettings = dataclasses.replace(filtering_settings(settings, scratch), batch_dir=folder)
    pair = (sample.read1, sample.read2)
    statistics = {}
    result = readsfilteringpipeline.filter_one(
        pair, readsfilteringpipeline.read_codes([pair], fsettings), fsettings, log, statistics)
    if result.ok:
        base = os.path.join(folder, sample.name + settings.filtered_suffix())
        sample.filtered = (base + "_1.fastq", base + "_2.fastq")
        sample.deduplicated = (base + "_dd_1.fastq", base + "_dd_2.fastq")
        sample.statistics = statistics.get(pair)
        sample.no_reads = result.no_reads
    return result


def _assembly(sample, settings, folder, scratch, log):
    """The deduplicated pair assembles; the pair before deduplication, beside it, fills (as
    make_confs.py would write the conf)."""
    plan, written = assemblyconf.confs_from_reads(list(sample.deduplicated), template=settings.assembly_template,
                                                  out=folder)
    if plan.problems:
        return batch.SampleResult(sample.name, ok=False, stage="making its conf", reason="; ".join(plan.problems))
    asettings = assemblypipeline.RunSettings(
        threads=settings.threads, memory_gb=settings.memory_gb, keep_intermediate=False,
        installation_directory=settings.installation_directory, batch_dir=folder)
    result = assemblypipeline.assemble_one(assemblyconf.load(written[0]), asettings, log)
    if result.ok:
        sample.genome = result.genome
    return result


def _genotyping(sample, settings, folder, scratch, log):
    gsettings = genotypingpipeline.RunSettings(
        batch_dir=folder, db_file=settings.genotyping_db_path(), min_reads=GENOTYPING_MIN_READS,
        min_share=GENOTYPING_MIN_SHARE, threads=settings.threads,
        installation_directory=settings.installation_directory, scratch_dir=scratch)
    return genotypingpipeline.genotype_one(sample.filtered, gsettings, log)


def _annotation(sample, settings, folder, scratch, log):
    if sample.genome is None:   # the template switched the final consensus off
        raise Skip("assembly delivered no genome")
    asettings = annotationpipeline.RunSettings(
        batch_dir=folder, installation_directory=settings.installation_directory, scratch_dir=scratch)
    result = annotationpipeline.annotate_one(sample.genome, asettings, log)
    if result.ok:
        base = os.path.join(folder, os.path.basename(sample.genome))
        sample.gff, sample.cds = base + "_annotation.gff", base + "_cds.fasta"
    return result


def _snp_calling(sample, settings, folder, scratch, log):
    ssettings = snpcallingpipeline.RunSettings(
        threads=settings.threads, base_quality=SNP_BASE_QUALITY, deduplication=True,
        reference_fasta=sample.genome, annotation_gff=sample.gff, cds_fasta=sample.cds, batch_dir=folder,
        installation_directory=settings.installation_directory, scratch_dir=scratch)
    return snpcallingpipeline.call_snps_one(sample.filtered, ssettings, log)


STAGE_FUNCTIONS = {FILTERING: _filtering, ASSEMBLY: _assembly, GENOTYPING: _genotyping,
                   ANNOTATION: _annotation, SNP_CALLING: _snp_calling}
