"""Run GRACy's bundled tools and fail loudly when they fail. Issue #12; design in ADR-0004.

GRACy used to run every tool through `os.system`, which discards the exit code, so a failed step
continued silently and could produce plausible but wrong output. Every call through this module
either succeeds or raises `ToolError`.

    runner = ToolRunner(installationDirectory, log=sample_log)
    runner.run("samtools", "view", "-bS", "in.sam", stdout="out.bam")

Arguments are passed as a list and never through a shell (no quoting or injection problems).
Python 3.7.
"""

import functools
import glob
import os
import re
import subprocess
import sys
import tempfile
import time

from toolpath import tool_path_env

STDERR_TAIL_LINES = 20
HIDDEN = "<hidden>"   # what a secret is shown as (#50)

# Tool name -> (conda env under src/, binary name[, script run by that env's python]).
# One table, so moving a tool between envs (#17, ADR-0002-style upgrades) is a one-line change.
# GRACy's own Python is the app env's (python3: src/condaApp, Python 3.12). The tools env (src/condaTools,
# Python 3.7; #193, ADR-0008) holds only bedtools, at 2.29.2 (#199, #200): from 2.30 its bamtofastq writes
# each read twice. There is no Python 2 (#17).
_TOOLS = ["bedtools"]
# Held at their old versions in a dedicated Python 3.6 env that replaced the Python 2 `conda2`
# (#17, ADR-0005): ragout 2.3, mummer 3.23, frozen at their last release (bcftools moved to current,
# #197; lofreq to its own env, #198).
_LEGACY = "nucmer ragout show-coords".split()

# Upgraded, each once it passed its step's bar (#61), in the current env (src/condaCurrent, Python 3.11;
# ADR-0008): samtools 1.25 (#194), bwa 0.7.19 and bowtie2 2.5.5 (#195); tabix and bgzip (htslib 1.25),
# picard 3.5.0, java (openjdk 21) and varscan 2.4.6 (#196); bcftools 1.25 (#197); exonerate, cd-hit and
# cap3, moved unchanged, lastz 1.04.60 and blast 2.17.0 (#199; blat, never called, removed; bedtools
# held at 2.29.2 in tools, its bamtofastq writing each read twice from 2.30); perl 5.32.1 and curl;
# khmer, prinseq, fastuniq and fastx_toolkit, moved unchanged, trim-galore 2.7.0 (#215: the Rust rewrite,
# which needs no cutadapt; 0.6.11 with cutadapt 5.2 since #200), seqtk 1.5 and jellyfish 2.3.1 (#200;
# bam2fastq replaced by samtools, bamfastq.py).
_CURRENT = ("samtools bwa bowtie2 tabix bgzip picard java varscan bcftools exonerate cd-hit-est cap3 "
            "lastz blastn tblastn makeblastdb perl curl "
            "interleave-reads.py normalize-by-median.py prinseq-lite.pl fastuniq fastq_to_fasta trim_galore seqtk jellyfish").split()

TOOLS = {name: ("condaTools", name) for name in _TOOLS}
TOOLS.update({name: ("condaCurrent", name) for name in _CURRENT})
TOOLS.update({name: ("condaLegacy", name) for name in _LEGACY})
# lofreq 2.1.5 in its own env (#198, ADR-0008): every build pins htslib <1.25, so it can't share
# current's; it moves there once a build against current's htslib exists.
TOOLS["lofreq"] = ("condaLofreq", "lofreq")
TOOLS.update({
    "python3": ("condaApp", "python"),
    # A Python wrapper (`#!/usr/bin/env python3`), so it's run by its own env's python (#193), beside
    # the bowtie2 that reads its indexes (#195).
    "bowtie2-build": ("condaCurrent", "python", "bowtie2-build"),
    # SPAdes 4.x lives in its own env and is run by that env's python (ADR-0002).
    "spades.py": ("condaSpades", "python", "spades.py"),
})

# Java tools whose jar the runner starts itself, with the table's `java` (#356): (the jar under that env's
# share/, found by pattern so an upgrade doesn't break it; the bioconda wrapper's memory defaults).
# bioconda's wrappers export LC_ALL=en_US.UTF-8, and where that locale isn't installed Java reads every
# file name as ASCII, so a non-ASCII path isn't found; they also prefer $JAVA_HOME's Java to the env's.
JARS = {
    "picard": ("picard-*/picard.jar", ["-Xms512m", "-Xmx2g"]),
    "varscan": ("varscan-*/VarScan.jar", ["-Xms1g", "-Xmx2g"]),
}
# Every Java tool gets LC_ALL set to a UTF-8 locale that exists here (utf8_locale), so Java reads
# non-ASCII file names; `java` itself runs webin-cli. Other tools keep the user's locale.
JAVA_TOOLS = {"picard", "varscan", "java"}
NO_UTF8_LOCALE = "no UTF-8 locale on this machine: Java tools can't read non-ASCII paths"


def _installed_locales():
    """What `locale -a` lists ([] if it can't be run)."""
    try:
        return subprocess.run(["locale", "-a"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              universal_newlines=True, errors="replace").stdout.split()
    except OSError:
        return []


def choose_utf8_locale(names):
    """C.UTF-8, else en_US.UTF-8, else any UTF-8 locale in `names` (as listed), else None."""
    def plain(name):
        return name.lower().replace("-", "")
    utf8 = [name for name in names if plain(name).endswith(".utf8")]
    for wanted in ("c.utf8", "en_us.utf8"):
        for name in utf8:
            if plain(name) == wanted:
                return name
    return utf8[0] if utf8 else None


@functools.lru_cache(maxsize=None)
def utf8_locale():
    """The UTF-8 locale Java tools run in, found once per run; None if the machine has none."""
    return choose_utf8_locale(_installed_locales())


# Tools that exit 0 when they fail, and the stderr line that gives them away (#52, ADR-0004
# addendum). Kept narrow: a tool is listed only when it's known to do this, so other tools' stderr
# chatter can never fail a run. prinseq-lite 0.20.4 (the last release) ends every error with
# exit(0): on a FASTQ broken part-way it prints "ERROR: ..." and keeps only the reads before it.
STDERR_FAILURES = {
    "prinseq-lite.pl": re.compile(r"^ERROR:.*$", re.M),
}


class UnknownToolError(ValueError):
    """A tool name that isn't in the table: a programming error, raised before anything runs."""


class ToolError(Exception):
    """A tool failed: it exited non-zero, or (for a tool in STDERR_FAILURES) exited 0 but printed
    an error, which is then `stderr_failure`. Carries what's needed to diagnose it."""

    def __init__(self, tool, command, returncode, stderr_tail, stderr_failure=None):
        self.tool = tool
        self.command = list(command)
        self.returncode = returncode
        self.stderr_tail = stderr_tail
        self.stderr_failure = stderr_failure
        how = ("exit %s, but it reported an error: %s" % (returncode, stderr_failure)
               if stderr_failure else "exit %s" % returncode)
        super().__init__("%s failed (%s): %s\n%s" % (tool, how, " ".join(self.command), stderr_tail))


def _tail(text, lines=STDERR_TAIL_LINES):
    return "\n".join(text.splitlines()[-lines:])


class SampleLog:
    """Where one sample's tool runs are logged (ADR-0004 decision 8).

    `summary`: the sample's open logFile.log; gets one line per run, plus the error block on
    failure. `detail_path`: tools.log; gets every run's full command and complete output.
    """

    def __init__(self, summary, detail_path):
        self.summary = summary
        self.detail_path = detail_path

    def record(self, tool, command, returncode, seconds, stdout_text, stderr_text, error=None):
        stamp = time.strftime("%H:%M:%S")
        # Start on a new line: the modules' own logFile.write() messages often omit "\n".
        if error is None:
            self.summary.write("\n%s OK %s (%.1f s)\n" % (stamp, tool, seconds))
        else:
            self.summary.write("\n%s FAILED %s exit %s\n%s\n" % (stamp, tool, returncode, error))
        self.summary.flush()
        with open(self.detail_path, "a") as fh:
            fh.write("=== %s %s exit %s (%.1f s)\n$ %s\n" % (
                stamp, tool, returncode, seconds, " ".join(command)))
            if stdout_text:
                fh.write("--- stdout\n" + stdout_text.rstrip("\n") + "\n")
            if stderr_text:
                fh.write("--- stderr\n" + stderr_text.rstrip("\n") + "\n")


    def note(self, text):
        """A line in tools.log that isn't a tool run's."""
        with open(self.detail_path, "a") as fh:
            fh.write(text + "\n")


class _StderrLog:
    """Default when no SampleLog is given (e.g. inside a helper script): pass tool output to our
    own stderr, which the outer run() that started us captures into tools.log."""

    def record(self, tool, command, returncode, seconds, stdout_text, stderr_text, error=None):
        for text in (stdout_text, stderr_text):
            if text:
                sys.stderr.write(text if text.endswith("\n") else text + "\n")
        sys.stderr.flush()

    def note(self, text):
        sys.stderr.write(text + "\n")
        sys.stderr.flush()


class ToolRunner:
    """Runs tools from one GRACy installation directory."""

    def __init__(self, installation_directory, tools=None, log=None, secrets=()):
        """`secrets`: values (e.g. a password passed on a command line) shown as <hidden> in
        everything the runner logs or raises; the tool itself still gets the real value (#50)."""
        self.installation_directory = installation_directory
        self.tools = TOOLS if tools is None else tools
        self.log = log if log is not None else _StderrLog()
        self.secrets = [str(x) for x in secrets if x]
        self._said_no_utf8 = False

    def _hide(self, text):
        for secret in self.secrets:
            text = text.replace(secret, HIDDEN)
        return text

    def argv(self, tool):
        """The command prefix that runs `tool` (the binary, or interpreter + script)."""
        try:
            env, *names = self.tools[tool]
        except KeyError:
            raise UnknownToolError("unknown tool %r: add it to toolrunner.TOOLS" % tool) from None
        bindir = self.installation_directory + "src/" + env + "/bin/"
        return [bindir + n for n in names]

    def _command(self, tool, args):
        """The full command for `tool` with `args`, and the files it needs that may be missing."""
        args = [str(a) for a in args]
        if tool not in JARS:
            command = self.argv(tool) + args
            return command, [command[0]]
        pattern, memory = JARS[tool]
        java = self.argv("java")[0]
        share = os.path.join(os.path.dirname(os.path.dirname(java)), "share", "")
        jars = sorted(glob.glob(share + pattern))
        jar = jars[-1] if jars else share + pattern
        java_option = [a.startswith(("-D", "-XX", "-Xm")) for a in args]   # sorted as the wrapper does
        options = [a for a, is_option in zip(args, java_option) if is_option]
        if not any(a.startswith("-Xm") for a in options):
            options = memory + options
        command = [java] + options + ["-jar", jar] + [a for a, is_option in zip(args, java_option) if not is_option]
        return command, [java, jar]

    def _environment(self, tool, env):
        """`env`, with a UTF-8 locale for a Java tool (#356)."""
        if tool not in JAVA_TOOLS:
            return env
        locale = utf8_locale()
        if locale is None:
            if not self._said_no_utf8 and hasattr(self.log, "note"):
                self.log.note(NO_UTF8_LOCALE)
            self._said_no_utf8 = True
            return env
        return dict(env, LC_ALL=locale)

    def run(self, tool, *args, stdout=None, stdin=None):
        """Run `tool` with `args`. `stdout`/`stdin`: optional file paths (replace `>` / `<`).

        Returns the captured stdout text ("" when it went to a file). Raises ToolError on a
        non-zero exit.
        """
        return self.run_pipeline([tool] + list(args), stdout=stdout, stdin=stdin)

    def run_best_effort(self, note, what, tool, *args, stdout=None, stdin=None):
        """Run a step the pipeline already copes with failing (it has its own fallback).

        Returns True on success. On a ToolError, writes "<what> failed: <reason>" to `note`
        (an open log file) and returns False instead of raising. Unknown tool names still raise.
        """
        try:
            self.run(tool, *args, stdout=stdout, stdin=stdin)
            return True
        except ToolError as exc:
            reason = ("%s exited %s" % (exc.tool, exc.returncode) if exc.returncode is not None
                      else "%s not installed" % exc.tool)
            note.write("\n%s failed: %s; continuing with the fallback\n%s\n" % (what, reason, exc.stderr_tail))
            note.flush()
            return False

    def run_pipeline(self, *stages, stdout=None, stdin=None):
        """Run `stages` connected by pipes, like `a | b | c`, without a shell.

        Each stage is a list: [tool, arg, ...]. Unlike a shell pipe, the exit code of EVERY
        stage is checked; the first failing stage raises ToolError.
        """
        commands = []
        for stage in stages:
            tool, args = stage[0], stage[1:]
            command, needed = self._command(tool, args)
            environment = tool
            if tool == "python3" and args and not str(args[0]).startswith("-"):
                tool = "%s %s" % (tool, os.path.basename(str(args[0])))   # name the helper script
            for path in needed:
                if not os.path.isfile(path):
                    raise ToolError(tool, [self._hide(c) for c in command], None,
                                    "not installed at %s (run install.sh)" % path)
            commands.append((tool, command, environment))

        out_fh = open(stdout, "wb") if stdout is not None else None   # binary-safe (BAM)
        in_fh = open(stdin, "rb") if stdin is not None else None
        # stderr of each stage goes to its own temp file, so a chatty stage can't fill a pipe
        # buffer and deadlock the chain.
        err_fhs = [tempfile.TemporaryFile() for _ in commands]
        procs = []
        env = tool_path_env(self.installation_directory)   # #33: wrappers call bare `java` etc.
        started = time.monotonic()
        try:
            prev = in_fh
            for i, (tool, command, environment) in enumerate(commands):
                last = i == len(commands) - 1
                proc = subprocess.Popen(
                    command, stdin=prev,
                    stdout=(out_fh if out_fh else subprocess.PIPE) if last else subprocess.PIPE,
                    stderr=err_fhs[i], env=self._environment(environment, env))
                if procs:
                    procs[-1].stdout.close()   # so the upstream stage sees SIGPIPE if we exit
                procs.append(proc)
                prev = proc.stdout
            captured = procs[-1].stdout.read() if not out_fh else b""
            if procs[-1].stdout:
                procs[-1].stdout.close()
            for proc in procs:
                proc.wait()
        finally:
            for fh in (out_fh, in_fh):
                if fh:
                    fh.close()
        seconds = time.monotonic() - started
        stdout_text = captured.decode("utf-8", "replace")
        stderrs = []
        for fh in err_fhs:
            fh.seek(0)
            stderrs.append(self._hide(fh.read().decode("utf-8", "replace")))
            fh.close()
        shown = [(tool, [self._hide(c) for c in command]) for tool, command, _ in commands]
        failure = None
        for (tool, command), proc, err in zip(shown, procs, stderrs):
            if proc.returncode != 0:
                failure = ToolError(tool, command, proc.returncode, _tail(err))
                break
            pattern = STDERR_FAILURES.get(tool)
            match = pattern.search(err) if pattern else None
            if match:
                failure = ToolError(tool, command, proc.returncode, _tail(err), stderr_failure=match.group(0).strip())
                break
        name = " | ".join(tool for tool, _, _ in commands)
        full = [w for i, (_, c) in enumerate(shown) for w in (["|"] if i else []) + c]
        self.log.record(name if failure is None else failure.tool, full,
                        0 if failure is None else failure.returncode, seconds,
                        self._hide(stdout_text), "\n".join(e for e in stderrs if e),
                        error=None if failure is None else str(failure))
        if failure is not None:
            raise failure
        return stdout_text


def remove_files(*patterns):
    """Replacement for `rm -f PATTERN ...`: delete matching files; missing ones are ignored."""
    import glob
    for pattern in patterns:
        for path in glob.glob(pattern) if glob.has_magic(pattern) else [pattern]:
            try:
                os.remove(path)
            except FileNotFoundError:
                pass


def remove_all(*patterns):
    """Replacement for `rm -rf PATTERN ...`: delete matching files and folders; missing ones are
    ignored."""
    import glob
    import shutil
    for pattern in patterns:
        for path in glob.glob(pattern) if glob.has_magic(pattern) else [pattern]:
            if os.path.isdir(path) and not os.path.islink(path):
                shutil.rmtree(path)
            else:
                try:
                    os.remove(path)
                except FileNotFoundError:
                    pass


def concat_files(dest, *sources):
    """Replacement for `cat SRC ... > DEST`. Like cat, a missing source is reported on stderr and
    skipped, and the others are still written."""
    import shutil
    with open(dest, "wb") as out:
        for src in sources:
            try:
                with open(src, "rb") as fh:
                    shutil.copyfileobj(fh, out)
            except FileNotFoundError:
                sys.stderr.write("concat_files: %s: No such file or directory\n" % src)
