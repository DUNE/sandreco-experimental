#!/usr/bin/env python3
"""Link check of the documentation, without Doxygen (ctest docs_kalman_links).

Checks, with the slug function of the Doxygen filter (docs/doxygen_kalman_filter.py), which follows the GitLab rules:

1. the GitLab slugs of a few example headings;
2. no page in docs/kalman/ has two headings with the same slug;
3. every relative link of every Markdown file in docs/: the target exists and, for a link with a fragment to a
   Markdown file, the fragment is the GitLab id of a heading of that file;
4. every link page.md#fragment into docs/kalman/ in any text file of the repository: the page exists and the fragment
   is the GitLab id of one of its headings.

Links inside code blocks, code spans and HTML comments are ignored.

The CI test job deletes src/ before ctest: --overlay gives a copy of the Markdown files of src/, made at configure
time, used only when src/ is missing. Code files of src/ are then not scanned for links into docs/kalman/.

Usage: check_kalman_links.py --root <repository> [--overlay <copy of src/*.md>]
"""

import argparse
import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "..", "docs"))

from doxygen_kalman_filter import MarkdownError, gitlab_ids, gitlab_slug, headings, split_fences  # noqa: E402

#: Examples of headings and their GitLab ids.
SLUG_EXAMPLES = [
    ("Outcome", "outcome"),
    ("`material_model` key", "material_model-key"),
    ("Engine and session", "engine-and-session"),
    ("Units, frame and field", "units-frame-and-field"),
]

_TEXT_EXTENSIONS = {".md", ".hpp", ".cpp", ".h", ".hh", ".cxx", ".txt", ".cmake", ".json", ".py", ".in", ".yml", ".dox"}
_MD_LINK = re.compile(r"(?<!!)\[[^\]]*\]\(\s*<?([^()\s<>]+)>?(?:\s+\"[^\"]*\")?\s*\)")
_MD_FRAGMENT = re.compile(r"([\w./-]*\.md)#([\w-]+)")
_CODE_SPAN = re.compile(r"(`+).+?\1", re.S)
_HTML_COMMENT = re.compile(r"<!--.*?-->", re.S)


class Repository:
    """Files of the repository, with the copy of the Markdown files of src/ when src/ is missing."""

    def __init__(self, root, overlay):
        self.root = os.path.realpath(root)
        self.overlay = os.path.realpath(overlay) if overlay else None
        self.use_overlay = self.overlay is not None and not os.path.isdir(os.path.join(self.root, "src"))

    def _disk(self, rel):
        if self.use_overlay and (rel == "src" or rel.startswith("src" + os.sep)):
            return os.path.join(self.overlay, rel)
        return os.path.join(self.root, rel)

    def rel(self, path):
        """Path relative to the root, or None if outside the repository."""
        rel = os.path.relpath(os.path.normpath(path), self.root)
        return None if rel.startswith("..") else rel

    def exists(self, rel):
        return os.path.exists(self._disk(rel))

    def read(self, rel):
        with open(self._disk(rel), encoding="utf-8", errors="replace") as f:
            return f.read()

    def text_files(self):
        """Relative paths of the text files to scan: not .git, not build or install trees."""
        tops = [(self.root, "")]
        if self.use_overlay:
            tops.append((os.path.join(self.overlay, "src"), "src"))
        for top, prefix in tops:
            for dirpath, dirnames, filenames in os.walk(top):
                rel_dir = os.path.join(prefix, os.path.relpath(dirpath, top)) if dirpath != top else prefix
                dirnames[:] = sorted(
                    d
                    for d in dirnames
                    if not d.startswith(".")
                    and not (rel_dir == "" and (d.startswith("build") or d.startswith("install")))
                    and not os.path.exists(os.path.join(dirpath, d, "CMakeCache.txt"))
                )
                for name in sorted(filenames):
                    if os.path.splitext(name)[1] in _TEXT_EXTENSIONS:
                        path = os.path.join(dirpath, name)
                        if os.path.getsize(path) < 2_000_000:
                            yield os.path.normpath(os.path.join(rel_dir, name))


def _blank(m):
    return re.sub(r"[^\n]", " ", m.group(0))


def prose(text):
    """Text with code blocks, code spans and HTML comments blanked out, line numbers kept."""
    out = []
    for is_code, chunk in split_fences(text):
        if is_code:
            out.append(re.sub(r"[^\n]", " ", chunk))
        else:
            out.append(_CODE_SPAN.sub(_blank, _HTML_COMMENT.sub(_blank, chunk)))
    return "".join(out)


def line_of(text, pos):
    return text.count("\n", 0, pos) + 1


class Checker:
    def __init__(self, repo):
        self.repo = repo
        self.errors = []
        self.links = 0
        self._ids = {}

    def error(self, where, message):
        self.errors.append("{}: {}".format(where, message))

    def ids(self, rel):
        if rel not in self._ids:
            self._ids[rel] = gitlab_ids(self.repo.read(rel))
        return self._ids[rel]

    def check_fragment(self, where, rel, fragment):
        self.links += 1
        if not self.repo.exists(rel):
            self.error(where, "target {} does not exist".format(rel))
        elif fragment and fragment not in self.ids(rel):
            self.error(where, "no heading of {} has the GitLab id #{}".format(rel, fragment))

    def check_examples(self):
        for heading, expected in SLUG_EXAMPLES:
            got = gitlab_slug(heading)
            if got != expected:
                self.error("slug", '"{}" gives "{}", expected "{}"'.format(heading, got, expected))

    def check_duplicates(self):
        kalman = os.path.join("docs", "kalman")
        for name in sorted(os.listdir(os.path.join(self.repo.root, kalman))):
            if name.endswith(".md"):
                rel = os.path.join(kalman, name)
                try:
                    headings(self.repo.read(rel), rel)
                except MarkdownError as e:
                    self.errors.append(str(e))

    def check_docs_pages(self, files):
        for rel in files:
            if not (rel.startswith("docs" + os.sep) and rel.endswith(".md")):
                continue
            text = prose(self.repo.read(rel))
            for m in _MD_LINK.finditer(text):
                target = m.group(1)
                if re.match(r"^[a-z][a-z0-9+.-]*:", target) or target.startswith("/"):
                    continue
                path, _, fragment = target.partition("#")
                target_rel = self.repo.rel(os.path.join(self.repo.root, os.path.dirname(rel), path)) if path else rel
                where = "{}:{}".format(rel, line_of(text, m.start()))
                if target_rel is None:
                    self.error(where, "link {} leaves the repository".format(target))
                    continue
                if target_rel.endswith(".md"):
                    self.check_fragment(where, target_rel, fragment)
                else:
                    self.links += 1
                    if not self.repo.exists(target_rel):
                        self.error(where, "target {} does not exist".format(target_rel))

    def check_links_into_kalman(self, files):
        kalman = os.path.join("docs", "kalman") + os.sep
        for rel in files:
            if rel.startswith("docs" + os.sep) and rel.endswith(".md"):
                continue  # checked with every other link of the page
            raw = self.repo.read(rel)
            text = prose(raw) if rel.endswith(".md") else raw
            for m in _MD_FRAGMENT.finditer(text):
                path, fragment = m.group(1), m.group(2)
                candidates = [
                    self.repo.rel(os.path.join(self.repo.root, os.path.dirname(rel), path)),
                    self.repo.rel(os.path.join(self.repo.root, path)),
                ]
                for target_rel in candidates:
                    if target_rel and target_rel.startswith(kalman):
                        self.check_fragment("{}:{}".format(rel, line_of(text, m.start())), target_rel, fragment)
                        break


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", required=True, help="repository root")
    parser.add_argument("--overlay", help="copy of the Markdown files of src/, used when src/ is missing")
    args = parser.parse_args(argv[1:])

    repo = Repository(args.root, args.overlay)
    checker = Checker(repo)
    files = list(repo.text_files())
    checker.check_examples()
    checker.check_duplicates()
    checker.check_docs_pages(files)
    checker.check_links_into_kalman(files)

    print(
        "{} files scanned, {} links checked{}".format(
            len(files), checker.links, " (src/ from the configure-time copy)" if repo.use_overlay else ""
        )
    )
    for e in checker.errors:
        print("error: " + e)
    if checker.errors:
        print("{} errors".format(len(checker.errors)))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
