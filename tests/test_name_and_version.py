"""The fork's name and version (#394, ADR-0013): GRACy-NG, versioned from 1.0.0.

The version is written once, in pyproject.toml; CITATION.cff and the manual's PDF give the same one. The name
users see is GRACy-NG: the README, the manual, the citation and the launcher's window. Files keep their names.
"""
import os
import re
import shutil
import subprocess
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANUAL = os.path.join(REPO, "docs", "manual")
NAME = "GRACy-NG"


def read(*parts):
    with open(os.path.join(REPO, *parts), encoding="utf-8") as fh:
        return fh.read()


def project(key):
    section = read("pyproject.toml").split("[project]", 1)[1].split("\n[", 1)[0]
    return re.search(r'(?m)^%s = "([^"]*)"$' % key, section).group(1)


class TheVersion(unittest.TestCase):
    def test_pyproject_names_gracy_ng_and_a_semantic_version(self):
        self.assertEqual(project("name"), NAME)
        # Any version, so a release changes pyproject.toml and CITATION.cff only (ADR-0013).
        self.assertRegex(project("version"), r"\A[1-9]\d*\.\d+\.\d+\Z")

    def test_citation_cff_gives_the_same_name_and_version(self):
        cff = read("CITATION.cff")
        self.assertRegex(cff, r'(?m)^title: "%s[: ]' % re.escape(NAME))
        self.assertEqual(re.search(r'(?m)^version: "?([^"\n]*)"?$', cff).group(1), project("version"))

    def test_no_other_file_writes_the_version(self):
        # One home for the version: a release changes pyproject.toml and CITATION.cff only.
        found = subprocess.run(["git", "grep", "-l", "-F", project("version"), "--", "README.md", "docs/manual",
                                "src/.GRACy_main.py"], cwd=REPO, capture_output=True, text=True).stdout.split()
        self.assertEqual(found, [])


class TheName(unittest.TestCase):
    def test_the_readme_and_the_manual_are_headed_gracy_ng(self):
        self.assertTrue(read("README.md").startswith("# %s — " % NAME))
        self.assertTrue(read("docs", "manual", "README.md").startswith("# %s user manual" % NAME))

    def test_the_launcher_window_is_titled_gracy_ng(self):
        self.assertRegex(read("src", ".GRACy_main.py"), r'top\.title\("%s"\)' % re.escape(NAME))

    def test_chapter_1_says_what_gracy_ng_is_and_how_to_cite_it(self):
        chapter = read("docs", "manual", "01-what-gracy-is.md")
        opening = chapter.split("\n## ", 1)[0]
        self.assertIn(NAME, opening)
        citing = chapter.split("## Citing GRACy", 1)[1].split("\n## ", 1)[0]
        fork = next(item for item in citing.split("\n- ") if "github.com/RichStanton" in item)
        self.assertIn(NAME, fork)

    def test_chapter_12_says_what_differs_in_gracy_ng(self):
        opening = read("docs", "manual", "12-differences-from-upstream.md").split("\n## ", 1)[0]
        self.assertIn(NAME, opening)

    def test_an_adr_records_the_name_and_version(self):
        decisions = os.listdir(os.path.join(REPO, "operations", "decisions"))
        adr = [name for name in decisions if name.startswith("ADR-0013")]
        self.assertEqual(len(adr), 1, decisions)
        text = read("operations", "decisions", adr[0])
        self.assertIn(NAME, text)
        self.assertIn("1.0.0", text)
        self.assertIn(adr[0], read("operations", "decisions", "README.md"))


class TheRepository(unittest.TestCase):
    """#396: the repository is RichStanton/GRACy-NG. Records of the past keep the links they were written with."""

    OLD = re.compile(r"RichStanton/GRACy(?!-NG)")
    HISTORY = ("operations/journal/", "operations/decisions/", "operations/HANDOFF.md", "operations/archive/",
               "archive/", "agent_workspace/")

    def test_no_current_file_names_the_old_repository(self):
        files = subprocess.run(["git", "ls-files"], cwd=REPO, capture_output=True, text=True).stdout.split()
        old = []
        for path in files:
            if path.startswith(self.HISTORY) or path == "tests/test_name_and_version.py":
                continue
            try:
                text = read(path)
            except (UnicodeDecodeError, IsADirectoryError, FileNotFoundError):
                continue
            old += ["%s: %s" % (path, m.group(0)) for m in self.OLD.finditer(text)]
        self.assertEqual(old, [])

    def test_the_clone_command_keeps_the_folder_called_gracy(self):
        # Cloning GRACy-NG.git would make a GRACy-NG folder; the manual's examples are in /home/ana/GRACy.
        clone = "git clone https://github.com/RichStanton/GRACy-NG.git GRACy\ncd GRACy\n"
        self.assertIn(clone, read("README.md"))
        self.assertIn(clone, read("docs", "manual", "02-installing.md"))


class TheManualsTitlePage(unittest.TestCase):
    DOCS_ENV = os.environ.get("DOCS_ENV", os.path.join(REPO, "src", "condaDocs"))

    @unittest.skipUnless(os.path.exists(os.path.join(DOCS_ENV, "bin", "pandoc")),
                         "no docs env (bash docs/manual/build.sh creates it); runs in manual.yml")
    def test_names_gracy_ng_and_the_version_from_pyproject(self):
        # The real build.sh on one chapter, with a made-up version, so it can only have come from pyproject.toml.
        with tempfile.TemporaryDirectory() as tmp:
            manual = os.path.join(tmp, "docs", "manual")
            os.makedirs(manual)
            for name in ("build.sh", "pdf-links.lua"):
                shutil.copy(os.path.join(MANUAL, name), manual)
            with open(os.path.join(manual, "01-alpha.md"), "w") as fh:
                fh.write("# 1. Alpha\n\nText.\n")
            with open(os.path.join(tmp, "pyproject.toml"), "w") as fh:
                fh.write('[project]\nname = "GRACy-NG"\nversion = "7.8.9"\n')
            typ = os.path.join(tmp, "manual.typ")
            env = dict(os.environ, DOCS_ENV=self.DOCS_ENV, CONDA=os.path.join(tmp, "no-conda"), MANUAL_TYP=typ)
            result = subprocess.run(["bash", os.path.join(manual, "build.sh"), os.path.join(tmp, "m.pdf")],
                                    env=env, capture_output=True, text=True, timeout=120)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(typ) as fh:
                head = fh.read()   # the chapter says neither, so both are from the title page
        self.assertIn(NAME, head)
        self.assertIn("version 7.8.9", head)

    def test_without_a_version_it_fails_and_says_so(self):
        with tempfile.TemporaryDirectory() as tmp:
            manual = os.path.join(tmp, "docs", "manual")
            os.makedirs(manual)
            shutil.copy(os.path.join(MANUAL, "build.sh"), manual)
            env = dict(os.environ, DOCS_ENV=self.DOCS_ENV, CONDA=os.path.join(tmp, "no-conda"))
            result = subprocess.run(["bash", os.path.join(manual, "build.sh"), os.path.join(tmp, "m.pdf")],
                                    env=env, capture_output=True, text=True, timeout=60)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("pyproject.toml", result.stderr)


if __name__ == "__main__":
    unittest.main()
