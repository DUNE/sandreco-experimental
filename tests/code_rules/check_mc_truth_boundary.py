#!/usr/bin/env python3
"""Check that the reconstruction does not depend on the Monte Carlo truth (ctest mc_truth_boundary).

Repository rule (AGENTS.md, docs/writing_new_modules.md): the library sand_tracker_mc_truth
(src/data/tracker/validation/mc_truth) gives access to the Monte Carlo truth and is for validation only. A
reconstruction component that used it, even through another library, would look good on simulation and could not run
on real data.
Only the directories of ALLOWED may use it. Two levels are checked:

1. Link level, transitive: no target outside ALLOWED reaches LIBRARY in the link graph, directly or through other
   targets. The graph is written at configure time by tests/code_rules/CMakeLists.txt (one line per target of the
   build: name, source directory, linked targets), so that the test does not need src/, which the CI test job deletes.
   Both the private and the interface link items count: a private link of a shared library is still loaded at run
   time by everything that links that library.
2. Source level: no code file of SOURCE_SCOPE outside ALLOWED includes a header of the mc_truth folder, which catches
   a header used without linking. Comments and string literals are blanked first (the lexer of
   check_framework_logging.py), so that an #include in a comment does not count. src/ comes from --overlay, a copy
   of its code files made at configure time, when src/ is missing.

Usage: check_mc_truth_boundary.py --root <repository> --graph <link graph file> [--overlay <copy of the src/ code>]
       check_mc_truth_boundary.py --print-source-scope
"""

import argparse
import collections
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_framework_logging import CODE_EXTENSIONS, blank_comments_and_literals  # noqa: E402

#: The library of the Monte Carlo truth.
LIBRARY = "sand_tracker_mc_truth"

#: Folder name of its headers: an include whose path has a component equal to it, or whose file name starts with it,
#: is an include of the Monte Carlo truth (<mc_truth/mc_truth.hpp>, "../mc_truth/mc_truth.hpp", "mc_truth.hpp").
HEADER_FOLDER = "mc_truth"

#: The allow-list, the only place where it is kept: (directory relative to the repository root, reason). A target
#: is allowed if its source directory is one of these or lies below one; a code file likewise.
ALLOWED = [
    ("src/data/tracker/validation",
     "the libraries of the validation: sand_tracker_validation_truth_comparison and the Monte Carlo truth itself "
     "(mc_truth)"),
    ("tests", "standalone tests and framework test modules: they compare the reconstruction with the truth"),
    ("src/processes/tracker/validation",
     "the validation modules: track_validation and seed_validation (the tracks and the seeds against the truth), "
     "ideal_tracks and ideal_candidates (tracks and track candidates built from the truth)"),
]

#: Folders whose code files are scanned for includes, relative to the repository root. tests/ is allowed as a whole.
SOURCE_SCOPE = ["include", "src"]

#: An #include directive of the blanked code: the directive keeps its quotes or angle brackets, the path is read
#: from the original text at the same position.
INCLUDE = re.compile(r"^[ \t]*#[ \t]*include[ \t]*([<\"])", re.MULTILINE)


def allowed_reason(rel):
    """Return the reason of the ALLOWED entry that covers the directory or file `rel`, or None."""
    for folder, reason in ALLOWED:
        if rel == folder or rel.startswith(folder + "/"):
            return reason
    return None


def read_graph(path):
    """Return {target: (source directory relative to the root, [linked targets])} from the configure-time file."""
    graph = {}
    with open(path, encoding="utf-8") as f:
        for number, line in enumerate(f, start=1):
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                raise SystemExit("error: {}:{}: expected 3 tab-separated fields, got {!r}".format(path, number, line))
            name, folder, links = fields
            graph[name] = (folder, [x for x in links.split(";") if x])
    return graph


def link_paths(graph, library):
    """Return {target: shortest link path from target to library}, for every target that reaches library."""
    users = collections.defaultdict(list)
    for name, (_, links) in graph.items():
        for dep in links:
            users[dep].append(name)
    # Backward search from the library: the first visit of a target is along a shortest path.
    nxt = {library: None}
    queue = collections.deque([library])
    while queue:
        dep = queue.popleft()
        for user in sorted(users[dep]):
            if user not in nxt:
                nxt[user] = dep
                queue.append(user)
    paths = {}
    for name in nxt:
        if name == library:
            continue
        path, cur = [name], name
        while nxt[cur] is not None:
            cur = nxt[cur]
            path.append(cur)
        paths[name] = path
    return paths


def check_links(graph):
    """Return (errors, number of allowed users) of the link level."""
    if LIBRARY not in graph:
        return ["{} is not a target of the link graph: was it renamed? Update LIBRARY".format(LIBRARY)], 0
    errors, allowed = [], 0
    for name, path in sorted(link_paths(graph, LIBRARY).items()):
        folder = graph[name][0]
        if allowed_reason(folder) is not None:
            allowed += 1
        else:
            errors.append("target {} ({}) links {}: {}".format(name, folder, LIBRARY, " -> ".join(path)))
    return errors, allowed


def truth_includes(text):
    """Return [(line number, include path)] of the includes of the Monte Carlo truth in the code `text`."""
    code = blank_comments_and_literals(text)
    found = []
    for m in INCLUDE.finditer(code):
        close = ">" if m.group(1) == "<" else '"'
        start = m.end()
        end = text.find(close, start)
        target = text[start:end] if end >= 0 else ""
        parts = target.replace("\\", "/").split("/")
        if HEADER_FOLDER in parts or parts[-1].startswith(HEADER_FOLDER):
            found.append((code.count("\n", 0, m.start()) + 1, target))
    return found


def scope_files(root, overlay):
    """Return ([(path relative to root, absolute path)], whether src/ came from the overlay)."""
    use_overlay = overlay is not None and not os.path.isdir(os.path.join(root, "src"))
    files = []
    for folder in SOURCE_SCOPE:
        base = overlay if use_overlay and folder == "src" else root
        top = os.path.join(base, folder)
        if not os.path.isdir(top):
            raise SystemExit("error: folder {} of the source scope not found under {}".format(folder, base))
        for dirpath, _, names in os.walk(top):
            for name in names:
                if os.path.splitext(name)[1] in CODE_EXTENSIONS:
                    full = os.path.join(dirpath, name)
                    files.append((os.path.relpath(full, base).replace(os.sep, "/"), full))
    return sorted(files), use_overlay


def check_sources(root, overlay):
    """Return (errors, number of files scanned, number of allowed includes, whether src/ came from the overlay)."""
    files, use_overlay = scope_files(root, overlay)
    errors, allowed = [], 0
    for rel, full in files:
        with open(full, encoding="utf-8") as f:
            text = f.read()
        for number, target in truth_includes(text):
            if allowed_reason(rel) is not None:
                allowed += 1
            else:
                errors.append("{}:{}: includes {} ({})".format(rel, number, target, HEADER_FOLDER))
    return errors, len(files), allowed, use_overlay


#: Examples of the include search: (code, expected include paths).
INCLUDE_EXAMPLES = [
    ("#include <mc_truth/mc_truth.hpp>\n", ["mc_truth/mc_truth.hpp"]),
    ('  #  include "../tracker/mc_truth/mc_truth.hpp"\n', ["../tracker/mc_truth/mc_truth.hpp"]),
    ('#include "mc_truth.hpp"\n#include <kalman/fit.hpp>\n', ["mc_truth.hpp"]),
    ("// #include <mc_truth/mc_truth.hpp>\n/* #include <mc_truth/x.hpp> */\n", []),
    ('auto s = "#include <mc_truth/mc_truth.hpp>";\n#include <tracker/not_mc_truth_related.hpp>\n', []),
]


def check_examples():
    """Return the errors of the include search on INCLUDE_EXAMPLES."""
    errors = []
    for code, expected in INCLUDE_EXAMPLES:
        got = [t for _, t in truth_includes(code)]
        if got != expected:
            errors.append("include example {!r}: expected {}, got {}".format(code, expected, got))
    return errors


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", help="repository root")
    parser.add_argument("--graph", help="link graph written at configure time")
    parser.add_argument("--overlay", help="copy of the code files of src/, used when src/ is missing")
    parser.add_argument("--print-source-scope", action="store_true", help="print SOURCE_SCOPE, separated by ';'")
    args = parser.parse_args(argv)
    if args.print_source_scope:
        sys.stdout.write(";".join(SOURCE_SCOPE))
        return 0
    if not args.root or not args.graph:
        parser.error("--root and --graph are required")

    errors = check_examples()
    graph = read_graph(args.graph)
    link_errors, link_allowed = check_links(graph)
    source_errors, scanned, source_allowed, use_overlay = check_sources(os.path.realpath(args.root), args.overlay)
    errors += link_errors + source_errors

    print("link level: {} targets, {} allowed users of {}".format(len(graph), link_allowed, LIBRARY))
    print(
        "source level: {} files of {} scanned{}, {} allowed includes".format(
            scanned, ", ".join(SOURCE_SCOPE), " (src/ from the configure-time copy)" if use_overlay else "",
            source_allowed
        )
    )
    for e in errors:
        print("error: " + e)
    if errors:
        print(
            "{} errors: the Monte Carlo truth is for validation only; only the directories of ALLOWED in "
            "tests/code_rules/check_mc_truth_boundary.py may use it (docs/writing_new_modules.md)".format(len(errors))
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
