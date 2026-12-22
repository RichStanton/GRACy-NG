"""What the threads and memory settings allow the assembly's steps, and the report of the SPAdes runs that
failed (#298, ADR-0010).

Only two steps can be given a memory limit: SPAdes, and the read normalisation before it. Used by the
pipeline and by the two helper scripts that run SPAdes (getBestAssembly.py, createCenterScaffold.py).
"""

import collections
import errno
import glob
import os
import re
import shutil

THREADS_PER_GB = 4      # with more, SPAdes' buffers for each thread don't fit, and it fails at once
NORMALISATION_GB = 4    # normalize-by-median.py reserves all it is given; its counts are the same from 1 GB
MIN_MEMORY_GB = 4

FAILURES_FILE = "spadesFailures.txt"   # getBestAssembly.py's list for the pipeline, in the sample folder
SPADES_OUTPUT = "outputSpades_*"       # getBestAssembly.py's SPAdes runs' folders, in the sample folder
OUT_OF_MEMORY = "out of memory"
NO_SCAFFOLDS = "no scaffolds"   # SPAdes ended well but assembled nothing (#427)

# How SPAdes 4.2 says it ran out, in its spades.log. Every log has "Memory limit set to", so not that.
_RAN_OUT = re.compile(r"unable to allocate|cannot allocate memory|bad_alloc|not enough memory|out of memory|"
                      r"insufficient memory|fit into available memory", re.I)

# One SPAdes run of stage 2: the read pairs it was given, its pass (1 or 2), and why it failed.
SpadesFailure = collections.namedtuple("SpadesFailure", "pairs number reason")


def spades_args(threads, memory_gb):
    """SPAdes' arguments for its threads and its memory limit."""
    return ["-t", str(min(int(threads), THREADS_PER_GB * int(memory_gb))), "-m", str(memory_gb)]


def normalisation_memory(memory_gb):
    """normalize-by-median.py's -M."""
    return "%de9" % min(int(memory_gb), NORMALISATION_GB)


def ran_out_of_memory(output_folder):
    """Whether the failed SPAdes run that wrote to `output_folder` says it ran out of memory."""
    try:
        with open(os.path.join(output_folder, "spades.log"), errors="replace") as fh:
            return any(_RAN_OUT.search(line) for line in fh)
    except OSError:
        return False


def out_of_memory_advice(memory_gb):
    return ("SPAdes ran out of memory at the limit of %s GB. Raise the memory limit and run the sample again."
            % memory_gb)


def write_spades_failures(runs, failures):
    with open(FAILURES_FILE, "w") as fh:
        fh.write("%d\n" % runs)
        for failure in failures:
            fh.write("%d\t%d\t%s\n" % failure)


def read_spades_failures():
    """(how many times SPAdes was run, the runs that failed)"""
    with open(FAILURES_FILE) as fh:
        runs = int(fh.readline())
        fields = [line.rstrip("\n").split("\t") for line in fh]
    return runs, [SpadesFailure(int(pairs), int(number), reason) for pairs, number, reason in fields]


def spades_warning(runs, failures):
    """The batch summary's phrase, or None if no run failed."""
    if not failures:
        return None
    memory = sum(f.reason == OUT_OF_MEMORY for f in failures)
    why = ""
    if memory:
        why = " (out of memory)" if memory == len(failures) else " (%d out of memory)" % memory
    return "%d of %d SPAdes runs failed%s" % (len(failures), runs, why)


def spades_log_lines(runs, failures, memory_gb):
    """logFile.log's lines: each run that failed, and what to do about memory."""
    if not failures:
        return []
    lines = ["WARNING! %s; the genome is made from the best of the others.\n" % spades_warning(runs, failures)]
    lines += ["- {:,} read pairs, pass {}: {}\n".format(*f) for f in failures]
    if any(f.reason == OUT_OF_MEMORY for f in failures):
        lines.append(out_of_memory_advice(memory_gb) + "\n")
    return lines


def remove_spades_output():
    """Remove getBestAssembly.py's SPAdes folders from the current (sample) folder, best effort (#412):
    the assembly has been chosen, so a folder that can't be removed is left, never a failure. Return the
    log lines for those left, or []."""
    left = []
    for folder in sorted(glob.glob(SPADES_OUTPUT)):
        try:
            shutil.rmtree(folder)
        except OSError as exc:
            left.append((folder, exc))
    return not_removed_lines(left)


def not_removed_lines(left):
    """logFile.log's lines for the SPAdes folders left, each with why. "Directory not empty" is what NFS
    gives when something still has a file in the folder open."""
    lines = []
    for folder, exc in left:
        why = " (on NFS, a file something still has open)" if exc.errno == errno.ENOTEMPTY else ""
        lines.append("WARNING! SPAdes output not all removed: %s: %s%s; remove it by hand\n" % (folder, exc, why))
    return lines
