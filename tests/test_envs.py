"""The conda envs GRACy installs (#193, ADR-0008): Miniforge, one file per env, an explicit lock per env.

GRACy's own Python (the app env) is separate from the bioinformatics tools (the tools env, every tool
at the version it had under Miniconda), and only conda-forge and bioconda are used: Anaconda's own
channels need a paid licence for organisations of 200+ people (bam2fastq, on its author's channel
only, was replaced by samtools in #200). These are text checks on the repo: they run without conda.
"""

import os
import re
import shutil
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src", "scripts", "utils"))

import toolrunner  # noqa: E402

ENVS = {"app": "condaApp", "current": "condaCurrent", "tools": "condaTools", "spades": "condaSpades",
        "legacy": "condaLegacy", "lofreq": "condaLofreq"}
CHANNELS = ("https://conda.anaconda.org/conda-forge/", "https://conda.anaconda.org/bioconda/")
# Held at today's versions in step 1 (the old base env's, #193): the tool steps #194-#200 move them.
TOOL_VERSIONS = {
    "bedtools": "2.29.2",
}
# Moved into the current env once each passed its step's bar (#61), pinned exactly.
CURRENT_VERSIONS = {"samtools": "1.25", "htslib": "1.25",   # #194
                    "bwa": "0.7.19", "bowtie2": "2.5.5",       # #195
                    "picard": "3.5.0", "varscan": "2.4.6",                     # #196
                    "openjdk": "21.0.8", "r-base": "4.2.3", "bcftools": "1.25",   # #197 (re-pinned beside bcftools)
                    "exonerate": "2.4.0", "cd-hit": "4.8.1", "cap3": "10.2011",   # #199, moved unchanged
                    "lastz": "1.04.60",   # #199
                    "blast": "2.17.0",   # #199
                    "perl": "5.32.1", "curl": "8.23.0",   # #200
                    # #200, moved unchanged (their last releases); screed is khmer's FASTQ reader
                    "khmer": "3.0.0a3", "screed": "1.0.4", "prinseq": "0.20.4", "fastuniq": "1.1",
                    "fastx_toolkit": "0.0.14",
                    "trim-galore": "2.7.0", "seqtk": "1.5",   # #215: trim-galore 2.x, the Rust rewrite, needs no cutadapt
                    "kmer-jellyfish": "2.3.1"}   # #200 (jellyfish 2.3 is packaged as kmer-jellyfish)


def read(*parts):
    with open(os.path.join(REPO, *parts)) as fh:
        return fh.read()


def lock_packages(env):
    """{name: (version, url)} from envs/<env>.lock, an explicit lock (`conda list --explicit`)."""
    packages = {}
    for line in read("envs", env + ".lock").splitlines():
        if line.startswith("http"):
            url = line.split("#")[0]
            name, version, _build = url.rsplit("/", 1)[1].rsplit(".conda", 1)[0].rsplit(".tar.bz2", 1)[0].rsplit("-", 2)
            packages[name] = (version, url)
    return packages


class EveryEnvIsDescribed(unittest.TestCase):

    def test_every_env_the_runner_uses_has_a_file_and_a_lock(self):
        used = {spec[0] for spec in toolrunner.TOOLS.values()}
        self.assertEqual(used, set(ENVS.values()))
        for env in ENVS:
            with self.subTest(env=env):
                self.assertTrue(os.path.isfile(os.path.join(REPO, "envs", env + ".yml")))
                self.assertIn("@EXPLICIT", read("envs", env + ".lock").splitlines())

    def test_only_conda_forge_and_bioconda(self):
        for env in ENVS:
            for name, (version, url) in lock_packages(env).items():
                with self.subTest(env=env, package=name):
                    self.assertTrue(url.startswith(CHANNELS), url)

    def test_the_env_files_name_no_anaconda_channel(self):
        for env in ENVS:
            with self.subTest(env=env):
                text = read("envs", env + ".yml")
                self.assertIn("nodefaults", text)
                self.assertNotRegex(text, r"(?m)^\s*-\s*(defaults|anaconda|main|r)\s*$")


class TheAppEnv(unittest.TestCase):
    """Only what GRACy's own code imports, on a supported Python."""

    def test_python_312_and_pyqt5_515(self):
        packages = lock_packages("app")
        self.assertTrue(packages["python"][0].startswith("3.12."), packages["python"])
        self.assertTrue(packages["pyqt"][0].startswith("5.15."), packages["pyqt"])
        for name in ("biopython", "matplotlib-base", "numpy", "pillow", "tk"):
            self.assertIn(name, packages)

    def test_biopython_past_the_186_hold(self):
        # 1.86 was held for Bio.pairwise2 and its skipping of text before a FASTA's first record. #225
        # moved annotation to PairwiseAligner and checks each genome itself, so the hold is lifted.
        self.assertEqual(lock_packages("app")["biopython"][0], "1.88")

    def test_no_tool_in_the_app_env(self):
        packages = lock_packages("app")
        for tool in ("samtools", "bowtie2", "blast", "picard", "openjdk", "perl"):
            self.assertNotIn(tool, packages)


class TheToolsEnv(unittest.TestCase):

    def test_every_tool_at_todays_version(self):
        packages = lock_packages("tools")
        for name, version in TOOL_VERSIONS.items():
            with self.subTest(package=name):
                self.assertEqual(packages[name][0], version)

    def test_its_own_python_37(self):
        self.assertTrue(lock_packages("tools")["python"][0].startswith("3.7."))


class TheCurrentEnv(unittest.TestCase):
    """Each tool moves in at an exact version once it passes its step's bar, and leaves the tools env."""

    def test_its_tools_at_their_pinned_versions(self):
        packages = lock_packages("current")
        for name, version in CURRENT_VERSIONS.items():
            with self.subTest(package=name):
                self.assertEqual(packages[name][0], version)
        self.assertRegex(read("envs", "current.yml"), r"(?m)^\s*-\s*samtools=1\.25\b")

    def test_cutadapt_has_left_it(self):
        # #215: Trim Galore 2.x is one binary that needs neither cutadapt nor its readers, nor pigz.
        packages = lock_packages("current")
        for name in ("cutadapt", "dnaio", "xopen", "python-isal", "python-zlib-ng"):
            with self.subTest(package=name):
                self.assertNotIn(name, packages)

    def test_python_311(self):
        # The newest every tool bound for it has a build for (khmer 3.0.0a3's stop at 3.11).
        self.assertTrue(lock_packages("current")["python"][0].startswith("3.11."))

    def test_perl_and_curl_are_run_from_it(self):
        # #200: perl 5.32.1, what bioconda's Perl packages build against. Its bin is first on PATH, so
        # every `#!/usr/bin/env perl` script (trim_galore, prinseq, fastqc) runs it too. curl does
        # ENA submission's uploads. perl-perl4-corelibs has no 5.32 build; GapFiller's one use of it,
        # getopts.pl, is core Getopt::Std now.
        for name in ("perl", "curl"):
            with self.subTest(tool=name):
                self.assertEqual(toolrunner.TOOLS[name], ("condaCurrent", name))
        for env in ENVS:
            with self.subTest(env=env):
                self.assertNotIn("perl-perl4-corelibs", lock_packages(env))

    def test_a_moved_tool_is_run_from_it_and_gone_from_the_tools_env(self):
        tools = lock_packages("tools")
        for name in ("samtools", "bwa", "bowtie2", "varscan", "exonerate", "cap3", "lastz"):
            with self.subTest(tool=name):
                self.assertEqual(toolrunner.TOOLS[name], ("condaCurrent", name))
                self.assertNotIn(name, tools)
        self.assertEqual(toolrunner.TOOLS["cd-hit-est"], ("condaCurrent", "cd-hit-est"))   # #199
        self.assertNotIn("cd-hit", tools)
        for name in ("blastn", "tblastn", "makeblastdb"):   # the blast package (#199)
            self.assertEqual(toolrunner.TOOLS[name], ("condaCurrent", name))
        self.assertNotIn("blast", tools)
        # #200: khmer's scripts, prinseq, fastuniq and fastx_toolkit's fastq_to_fasta
        for name, package in (("interleave-reads.py", "khmer"), ("normalize-by-median.py", "khmer"),
                              ("prinseq-lite.pl", "prinseq"), ("fastuniq", "fastuniq"),
                              ("fastq_to_fasta", "fastx_toolkit"),
                              ("trim_galore", "trim-galore"), ("seqtk", "seqtk"), ("jellyfish", "jellyfish")):   # #200
            with self.subTest(tool=name):
                self.assertEqual(toolrunner.TOOLS[name], ("condaCurrent", name))
                self.assertNotIn(package, tools)
        for package in ("dnaio", "xopen", "fastqc"):   # cutadapt's reader and Trim Galore's QC, with them
            self.assertNotIn(package, tools)
        self.assertNotIn("cutadapt", toolrunner.TOOLS)   # #215: Trim Galore 2.x needs none

    def test_blat_is_not_installed(self):
        # #199: installed, never called; removed from the install (ADR-0008).
        self.assertNotIn("blat", toolrunner.TOOLS)
        for env in ENVS:
            with self.subTest(env=env):
                self.assertNotIn("blat", lock_packages(env))
                self.assertNotRegex(read("envs", env + ".yml"), r"(?m)^\s*-\s*blat\b")

    def test_tabix_and_bgzip_are_its_htslibs(self):
        # #196: htslib 1.25 (from #194) ships both; tabix 1.11 and its htslib 1.10.2 left the tools env.
        tools = lock_packages("tools")
        for name in ("tabix", "bgzip"):
            with self.subTest(tool=name):
                self.assertEqual(toolrunner.TOOLS[name], ("condaCurrent", name))
        self.assertNotIn("tabix", tools)
        self.assertNotIn("htslib", tools)

    def test_picard_and_java_with_their_r_and_jdk(self):
        # #196: picard 3 needs Java 17+; webin-cli and varscan's wrapper run on the same java.
        tools = lock_packages("tools")
        self.assertEqual(toolrunner.TOOLS["picard"], ("condaCurrent", "picard"))
        self.assertEqual(toolrunner.TOOLS["java"], ("condaCurrent", "java"))
        for name in ("picard", "openjdk", "r-base"):
            with self.subTest(package=name):
                self.assertNotIn(name, tools)

    def test_bcftools_shares_its_htslib_and_left_the_legacy_env(self):
        # #197: bcftools 1.25 beside samtools 1.25, on the one htslib.
        self.assertEqual(toolrunner.TOOLS["bcftools"], ("condaCurrent", "bcftools"))
        self.assertNotIn("bcftools", lock_packages("legacy"))
        self.assertEqual(lock_packages("current")["htslib"][0], "1.25")


class TheLofreqEnv(unittest.TestCase):
    """#198: every bioconda build of lofreq 2.1.5 pins htslib <1.25, so it can't share the current
    env's htslib 1.25; it gets its own env, with htslib 1.24, until a build against 1.25 exists."""

    def test_lofreq_215_on_htslib_124_and_out_of_the_legacy_env(self):
        lofreq = lock_packages("lofreq")
        self.assertEqual(lofreq["lofreq"][0], "2.1.5")
        self.assertEqual(lofreq["htslib"][0], "1.24")
        self.assertEqual(toolrunner.TOOLS["lofreq"], ("condaLofreq", "lofreq"))
        self.assertNotIn("lofreq", lock_packages("legacy"))
        self.assertNotIn("lofreq", lock_packages("current"))

    def test_the_env_file_pins_both(self):
        text = read("envs", "lofreq.yml")
        self.assertRegex(text, r"(?m)^\s*- lofreq=2\.1\.5$")
        self.assertRegex(text, r"(?m)^\s*- htslib=1\.24$")

    def test_its_bin_is_not_on_the_shared_path(self):
        # lofreq puts its own bin first when it starts its wrapper, so the wrapper's bare `lofreq`,
        # `bcftools` and `python` are this env's; on GRACy's PATH its htslib-1.24 tools would shadow
        # nothing useful and could shadow current's.
        import toolpath
        self.assertNotIn("condaLofreq", toolpath.tool_path_env("/opt/gracy/", env={"PATH": ""})["PATH"])


class TheInstaller(unittest.TestCase):

    def setUp(self):
        self.text = read("install.sh")

    def test_miniforge_not_miniconda(self):
        self.assertIn("Miniforge3", self.text)
        self.assertNotIn("Miniconda3", self.text)
        self.assertNotIn("repo.anaconda.com", self.text)
        self.assertNotRegex(self.text, r"-c\s+anaconda\b")

    def test_miniforge_is_pinned_to_a_release(self):
        # Superseding ADR-0001's Miniconda pin: a fixed Miniforge release, never "latest".
        self.assertRegex(self.text, r'MINIFORGE_VERSION="\d+\.\d+\.\d+-\d+"')
        self.assertNotIn("latest", self.text)

    def test_never_writes_conda_config(self):
        # The old installer's `conda config --add channels bioconda` wrote ~/.condarc, which then
        # added `defaults` to every conda on the machine.
        self.assertNotRegex(self.text, r"conda config\b")

    def test_each_env_is_created_from_its_lock(self):
        for env, folder in ENVS.items():
            with self.subTest(env=env):
                self.assertRegex(self.text, r"%s:%s\b" % (env, folder))
        self.assertIn('lock="./envs/$env.lock"', self.text)
        self.assertRegex(self.text, r'conda_ create -q -y -p "\./src/\$folder" --file "\$lock"')
        # conda_ is conda with the scratch HOME, so no user config reaches the install (#193)
        self.assertIn('conda_ () { HOME="$condaHome" XDG_CONFIG_HOME="$condaHome" ./src/miniforge/bin/conda "$@"; }', self.text)

    def test_every_env_folder_and_miniforge_are_ignored(self):
        # Each holds tens of thousands of files: untracked, they swamp git (and VS Code's git view).
        # Without a trailing slash, so that a *symlink* of that name is ignored too: a worktree has no
        # environments of its own and links each to the main checkout's, and a pattern ending in a slash
        # matches only a directory. Committed, such a link is self-referential, and the next checkout
        # replaces the real environment with a link to itself (#437).
        ignored = {line.strip() for line in read(".gitignore").splitlines()}
        for folder in list(ENVS.values()) + ["miniforge"]:
            with self.subTest(folder=folder):
                self.assertIn("src/%s" % folder, ignored)

    def test_git_ignores_a_symlink_at_an_env_path(self):
        """The behaviour the patterns are for, asked of git itself rather than of the file's text."""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory(prefix="gitignore_") as tmp:
            run = lambda *a: subprocess.run(a, cwd=tmp, capture_output=True, text=True)   # noqa: E731
            run("git", "init", "-q", ".")
            shutil.copy(os.path.join(REPO, ".gitignore"), os.path.join(tmp, ".gitignore"))
            os.makedirs(os.path.join(tmp, "src"))
            for folder in list(ENVS.values()) + ["miniforge"]:
                link = os.path.join(tmp, "src", folder)
                os.symlink(os.path.join(tmp, "src", folder), link)   # as a worktree's link ends up
                with self.subTest(folder=folder):
                    self.assertEqual(run("git", "check-ignore", "-q", "src/" + folder).returncode, 0,
                                     "git would let `git add -A src` commit src/%s" % folder)

    def test_gracy_runs_on_the_app_env(self):
        self.assertIn('echo "#!"$installationPath"/src/condaApp/bin/python" >GRACy.py', self.text)


if __name__ == "__main__":
    unittest.main()
