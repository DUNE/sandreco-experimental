#!/usr/bin/env python3
"""Doxygen input filter for the Kalman pages in docs/kalman/ (FILTER_PATTERNS in Doxyfile.in).

The sources are written for GitLab: plain headings, and links to a section as [text](page.md#slug), where slug is the
id that GitLab generates from the heading (gitlab_slug below). Doxygen 1.9.1 does not know these ids and writes such a
link as a raw href, dead in the HTML. For a Markdown file in docs/kalman/ this filter:

- appends the page label {#kalman_<page>} to the title (the first level-1 heading), and {#kalman-<page>-<slug>} to
  every other heading; <page> is the file stem, README -> readme, and the page label of kalman_in_brief.md is
  kalman_in_brief;
- rewrites [text](page.md#slug) and [text](#slug) into \\ref kalman-<page>-<slug> "text", which Doxygen resolves
  across pages; a link to the slug of a title becomes a \\ref to the page label;
- in README.md, turns the list of pages, "- [Title](page.md): description", into \\subpage entries, so that the pages
  are children of README.md in the Doxygen page tree;
- stops with an error, and no output, if two headings of the page give the same slug: GitLab would append -1 to the
  second one, and the links would silently point to the first.

Other Markdown files pass through unchanged, except their links to a section of a page in docs/kalman/, which are
rewritten as above (for example in src/data/common/material/README.md).

Link texts: quotes are escaped for \\ref; line breaks become spaces. Backticks are dropped, because Doxygen 1.9.1
prints the text of \\ref literally: in the Doxygen HTML a link text in code font is shown in normal font.

Usage: doxygen_kalman_filter.py <file.md>, output on stdout. Standard library only. The functions are also used by
tests/docs/check_kalman_links.py.
"""

import html
import os
import re
import sys

#: Directory of the Kalman pages.
KALMAN_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kalman")

_FENCE = re.compile(r"^ {0,3}(```|~~~)")
_HEADING = re.compile(r"^ {0,3}(#{1,6})[ \t]+(.*?)(?:[ \t]+#+)?[ \t]*$")
_CODE_SPAN = re.compile(r"(`+)(.+?)\1", re.S)
_LINK = re.compile(r"(?<!!)\[([^\]]+)\]\(([^()\s#]*)#([^()\s]+)\)")
_SUBPAGE = re.compile(r"^- \[([^\]]+)\]\(([a-z_]+)\.md\):", re.M)


class MarkdownError(Exception):
    """A page that cannot be filtered correctly (duplicate slugs)."""


def gitlab_slug(text):
    """Id that GitLab generates for a heading, from the Markdown source of the heading text.

    The rules of the GitLab Markdown documentation, applied to the rendered text of the heading: lowercase; every
    character that is not a letter, a digit, an underscore, a space or a hyphen is removed; spaces become hyphens; two
    or more hyphens in a row become one. A repeated id in the same page gets -1, -2, ... in GitLab: that case is not
    handled here, it is rejected by headings().
    """
    s = rendered_text(text).strip().lower()
    s = re.sub(r"[^\w\- ]", "", s)
    s = s.replace(" ", "-")
    return re.sub(r"-{2,}", "-", s)


def rendered_text(markdown):
    """Plain text of an inline Markdown fragment, as GitLab renders it.

    Code spans keep their content; links and images keep their text; HTML tags, emphasis markers and backslash
    escapes are removed; entities are decoded.
    """
    parts = []
    pos = 0
    for m in _CODE_SPAN.finditer(markdown):
        parts.append(_rendered_plain(markdown[pos : m.start()]))
        parts.append(m.group(2).strip() if m.group(2).strip() else m.group(2))
        pos = m.end()
    parts.append(_rendered_plain(markdown[pos:]))
    return "".join(parts)


def _rendered_plain(s):
    s = re.sub(r"!\[([^\]]*)\]\([^)]*\)", r"\1", s)
    s = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", s)
    s = re.sub(r"<[^>]+>", "", s)
    s = re.sub(r"\\(.)", r"\1", s)
    s = s.replace("*", "")
    s = re.sub(r"(?<![\w])_(.+?)_(?![\w])", r"\1", s)
    return html.unescape(s)


def split_fences(text):
    """Split a Markdown text into (is_code, chunk) pieces, is_code true for fenced code blocks, fences included."""
    pieces = []
    current = []
    in_code = False
    fence = None
    for line in text.splitlines(keepends=True):
        m = _FENCE.match(line)
        if not in_code and m:
            if current:
                pieces.append((False, "".join(current)))
            current = [line]
            in_code = True
            fence = m.group(1)
        elif in_code and m and m.group(1) == fence:
            current.append(line)
            pieces.append((True, "".join(current)))
            current = []
            in_code = False
        else:
            current.append(line)
    if current:
        pieces.append((in_code, "".join(current)))
    return pieces


def _raw_headings(text):
    """(level, title source) of the ATX headings of a Markdown text outside code blocks."""
    result = []
    for is_code, chunk in split_fences(text):
        if is_code:
            continue
        for line in chunk.splitlines():
            m = _HEADING.match(line)
            if m:
                result.append((len(m.group(1)), m.group(2)))
    return result


def headings(text, name="<text>"):
    """Headings of a Markdown text outside code blocks, as a list of (level, title source, slug).

    Raises MarkdownError if two headings give the same slug.
    """
    result = []
    seen = {}
    for level, title in _raw_headings(text):
        slug = gitlab_slug(title)
        if slug in seen:
            raise MarkdownError(
                '{}: headings "{}" and "{}" both give the GitLab id "{}"; rename one of them'.format(
                    name, seen[slug], title, slug
                )
            )
        seen[slug] = title
        result.append((level, title, slug))
    return result


def gitlab_ids(text):
    """Set of the heading ids that GitLab generates for a Markdown text, -1, -2, ... appended to repeated ids."""
    ids = set()
    for _, title in _raw_headings(text):
        slug = gitlab_slug(title)
        candidate = slug
        n = 0
        while candidate in ids:
            n += 1
            candidate = "{}-{}".format(slug, n)
        ids.add(candidate)
    return ids


def page_name(path):
    """Page name used in the Doxygen ids: the file stem, lowercase (README -> readme)."""
    return os.path.splitext(os.path.basename(path))[0].lower()


def page_label(path):
    """Doxygen label of a Kalman page: kalman_<page>, without doubling the prefix of kalman_in_brief."""
    name = page_name(path)
    return name if name.startswith("kalman_") else "kalman_" + name


def section_id(path, slug):
    """Doxygen id of the heading with GitLab id slug in the Kalman page path."""
    return "kalman-{}-{}".format(page_name(path), slug)


def is_kalman_page(path):
    """True if path is a Markdown file directly in docs/kalman/."""
    path = os.path.realpath(path)
    return os.path.dirname(path) == os.path.realpath(KALMAN_DIR) and path.endswith(".md")


_slug_cache = {}


def _page_slugs(path):
    """Slug of the title and set of all slugs of a Kalman page (cached)."""
    path = os.path.realpath(path)
    if path not in _slug_cache:
        with open(path, encoding="utf-8") as f:
            hs = headings(f.read(), path)
        title = next((slug for level, _, slug in hs if level == 1), None)
        _slug_cache[path] = (title, {slug for _, _, slug in hs})
    return _slug_cache[path]


def _ref_text(text):
    text = " ".join(text.replace("`", "").split())
    return text.replace("\\", "\\\\").replace('"', '\\"')


def _rewrite_links(path, chunk):
    """Rewrite the links to sections of Kalman pages in a non-code chunk, leaving code spans untouched."""

    def replace(m):
        target = m.group(2)
        target_path = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(path)), target)) if target else path
        if not is_kalman_page(target_path) or not os.path.exists(target_path):
            return m.group(0)
        slug = m.group(3)
        title, slugs = _page_slugs(target_path)
        if slug not in slugs:
            sys.stderr.write("{}: link to unknown section {}#{}\n".format(path, target or page_name(path) + ".md", slug))
        ref = page_label(target_path) if slug == title else section_id(target_path, slug)
        return '\\ref {} "{}"'.format(ref, _ref_text(m.group(1)))

    out = []
    pos = 0
    for m in _CODE_SPAN.finditer(chunk):
        out.append(_LINK.sub(replace, chunk[pos : m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(_LINK.sub(replace, chunk[pos:]))
    return "".join(out)


def _add_ids(path, chunk, state):
    lines = chunk.splitlines(keepends=True)
    for i, line in enumerate(lines):
        m = _HEADING.match(line.rstrip("\n"))
        if not m:
            continue
        slug = gitlab_slug(m.group(2))
        if len(m.group(1)) == 1 and not state["title"]:
            anchor = page_label(path)
            state["title"] = True
        else:
            anchor = section_id(path, slug)
        end = "\n" if line.endswith("\n") else ""
        lines[i] = "{} {{#{}}}{}".format(line.rstrip("\n").rstrip(), anchor, end)
    return "".join(lines)


def filter_markdown(path, text):
    """Filtered text of the Markdown file path for Doxygen (see the module documentation)."""
    kalman = is_kalman_page(path)
    if kalman:
        headings(text, path)
    state = {"title": False}
    out = []
    for is_code, chunk in split_fences(text):
        if is_code:
            out.append(chunk)
            continue
        if kalman:
            chunk = _add_ids(path, chunk, state)
            if page_name(path) == "readme":
                chunk = _SUBPAGE.sub(lambda m: '- \\subpage {} "{}":'.format(
                    page_label(m.group(2) + ".md"), _ref_text(m.group(1))), chunk)
        out.append(_rewrite_links(path, chunk))
    return "".join(out)


def main(argv):
    if len(argv) != 2:
        sys.stderr.write("usage: {} <file.md>\n".format(argv[0]))
        return 2
    with open(argv[1], encoding="utf-8") as f:
        text = f.read()
    try:
        result = filter_markdown(argv[1], text)
    except MarkdownError as e:
        sys.stderr.write("error: {}\n".format(e))
        return 1
    sys.stdout.buffer.write(result.encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
