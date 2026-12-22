#!/usr/bin/env python3
"""Check that the tracker components log and throw through the framework (ctest framework_logging).

Repository rule (AGENTS.md, docs/writing_new_modules.md): logging and exceptions go through the ufw macros
(UFW_DEBUG, UFW_INFO, UFW_WARN, UFW_ERROR, UFW_EXCEPT, UFW_ASSERT, UFW_FATAL). This script scans the code files of
SCOPE and fails, naming file and line, on:

- a raw `throw` (a rethrow `throw;` inside a catch is allowed);
- direct printing: std::cout, std::cerr, std::clog, printf and its family, puts, fmt::print, ROOT's Printf;
- direct spdlog calls: `spdlog::` and the SPDLOG_* macros;
- leaving the program: abort, exit, quick_exit, _Exit, std::terminate (UFW_FATAL is the framework way).

Comments, string literals (raw strings included) and character literals are blanked before the search, so text in
them is never flagged. Before the scan the script checks its lexer on the examples of LEXER_EXAMPLES.

Only SCOPE is scanned: other components do not follow the rule yet and would fail. ALLOWED lists the occurrences that
must stay, each with its reason.

The CI test job deletes src/ before ctest: --overlay gives a copy of the code files of the src/ part of SCOPE, made
at configure time (tests/code_rules/CMakeLists.txt), used only when src/ is missing.

Usage: check_framework_logging.py --root <repository> [--overlay <copy of the src/ part of SCOPE>]
       check_framework_logging.py --print-scope
"""

import argparse
import os
import re
import sys

#: Folders scanned, relative to the repository root.
SCOPE = [
    "include/tracker",
    "src/data/common/geoinfo",
    "src/data/common/magnetic_field",
    "src/data/common/material",
    "src/data/common/particle_table",
    "src/data/tracker/kalman",
    "src/data/tracker/kalman_bridge",
    "src/data/tracker/kalman_engine",
    "src/data/tracker/finding",
    "src/data/tracker/validation",
    "src/data/tracker/seeding",
    "src/processes/tracker",
]

#: Extensions of the code files scanned.
CODE_EXTENSIONS = {".h", ".hh", ".hpp", ".hxx", ".c", ".cc", ".cpp", ".cxx", ".icc", ".tpp"}

#: Occurrences that must stay: (path relative to the root, rule name, text of the code on the line, reason). Matched on
#: the text rather than the line number, so that edits elsewhere in the file do not invalidate an entry.
ALLOWED = []

#: (rule name, pattern). Applied to the code with comments and literals blanked.
RULES = [
    ("raw throw", re.compile(r"\bthrow\b(?!\s*;)")),
    ("direct printing", re.compile(r"\bstd::(cout|cerr|clog|wcout|wcerr|wclog)\b|(?<![\w:])(cout|cerr|clog)\s*<<")),
    ("direct printing", re.compile(r"(?<![\w.>])(std::)?(printf|fprintf|vprintf|vfprintf|puts|fputs|putchar)\s*\(")),
    ("direct printing", re.compile(r"\bfmt::v?f?print(ln)?\s*\(|\bstd::print(ln)?\s*\(|(?<![\w.>])Printf\s*\(")),
    ("direct spdlog call", re.compile(r"\bspdlog::|\bSPDLOG_[A-Z_]+\b")),
    ("leaving the program", re.compile(r"(?<![\w.>])(std::)?(abort|exit|quick_exit|_Exit)\s*\(|\bstd::terminate\b")),
]

#: Lexer examples: (code, expected rule names, in order).
LEXER_EXAMPLES = [
    ('UFW_EXCEPT(std::invalid_argument, "do not throw std::cout");', []),
    ("// throw std::logic_error(\"x\");\nint a;", []),
    ("/* std::cerr << 1;\n   printf(\"x\"); */ int b;", []),
    ('auto s = R"x(throw ")" spdlog::info)x"; throw;', []),
    ("char c = '\"'; int n = 1'000; throw std::out_of_range(\"i\");", ["raw throw"]),
    ('auto t = u8"throw"; std::cout << t;', ["direct printing"]),
    ("catch (...) { throw; } SPDLOG_ERROR(\"{}\", e.what());", ["direct spdlog call"]),
    ("std::fprintf(stderr, \"x\"); m.printf(1); exit(1); obj.exit(2);", ["direct printing", "leaving the program"]),
    ("void rethrow_all(); int throws = 0; spdlog::warn(\"x\");", ["direct spdlog call"]),
]


def blank_comments_and_literals(text):
    """Return `text` with comments, string and character literals replaced by spaces; newlines are kept."""
    out = []
    i, n = 0, len(text)

    def blank(segment):
        return "".join(ch if ch == "\n" else " " for ch in segment)

    while i < n:
        c = text[i]
        if text.startswith("//", i):
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(blank(text[i:j]))
            i = j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append(blank(text[i:j]))
            i = j
        elif c == '"':
            # Raw string: R"delim( ... )delim", with an optional encoding prefix before R
            prefix = re.search(r"(?:u8|u|U|L)?R$", text[max(0, i - 3) : i])
            if prefix and (i - len(prefix.group(0)) == 0 or not re.match(r"\w", text[i - len(prefix.group(0)) - 1])):
                k = text.find("(", i)
                delim = text[i + 1 : k]
                end = text.find(")" + delim + '"', k)
                j = n if end < 0 else end + len(delim) + 2
            else:
                j = i + 1
                while j < n and text[j] != '"':
                    j += 2 if text[j] == "\\" else 1
                j = min(j + 1, n)
            out.append('"' + blank(text[i + 1 : j - 1]) + '"' if j - i >= 2 else blank(text[i:j]))
            i = j
        elif c == "'":
            # A digit separator (1'000) follows a digit of a number; a character literal follows anything else, or an
            # encoding prefix (u8'a', L'a').
            m = re.search(r"(\w+)$", text[max(0, i - 64) : i])
            if m and m.group(1)[0].isdigit():
                out.append(c)
                i += 1
                continue
            j = i + 1
            while j < n and text[j] != "'" and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            out.append("'" + blank(text[i + 1 : j - 1]) + "'" if j - i >= 2 else blank(text[i:j]))
            i = j
        else:
            out.append(c)
            i += 1
    return "".join(out)


def find_violations(text):
    """Return [(line number, rule name, code line)] for the code `text`, in order of line and rule."""
    code = blank_comments_and_literals(text)
    found = []
    for number, (line, original) in enumerate(zip(code.split("\n"), text.split("\n")), start=1):
        for name, pattern in RULES:
            if pattern.search(line) and (not found or found[-1][:2] != (number, name)):
                found.append((number, name, original.strip()))
    return found


def check_lexer():
    """Return the errors of the lexer on LEXER_EXAMPLES."""
    errors = []
    for code, expected in LEXER_EXAMPLES:
        got = [name for _, name, _ in find_violations(code)]
        if got != expected:
            errors.append("lexer example {!r}: expected {}, got {}".format(code, expected, got))
    return errors


def scope_files(root, overlay):
    """Return [(path relative to root, absolute path)] of the code files of SCOPE, sorted; src/ comes from overlay if
    it is missing from root."""
    use_overlay = overlay is not None and not os.path.isdir(os.path.join(root, "src"))
    files = []
    for folder in SCOPE:
        base = overlay if use_overlay and folder.startswith("src/") else root
        top = os.path.join(base, folder)
        if not os.path.isdir(top):
            raise SystemExit("error: folder {} of the scope not found under {}".format(folder, base))
        for dirpath, _, names in os.walk(top):
            for name in names:
                if os.path.splitext(name)[1] in CODE_EXTENSIONS:
                    full = os.path.join(dirpath, name)
                    files.append((os.path.relpath(full, base).replace(os.sep, "/"), full))
    return sorted(files), use_overlay


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", help="repository root")
    parser.add_argument("--overlay", help="copy of the code files of the src/ part of SCOPE, used when src/ is missing")
    parser.add_argument("--print-scope", action="store_true", help="print the folders of SCOPE, separated by ';'")
    args = parser.parse_args(argv)
    if args.print_scope:
        sys.stdout.write(";".join(SCOPE))
        return 0
    if not args.root:
        parser.error("--root is required")

    errors = check_lexer()
    files, use_overlay = scope_files(os.path.realpath(args.root), args.overlay)
    used = set()
    for rel, full in files:
        with open(full, encoding="utf-8") as f:
            text = f.read()
        for number, name, line in find_violations(text):
            allowed = [k for k, (path, rule, code, _) in enumerate(ALLOWED) if (path, rule, code) == (rel, name, line)]
            if allowed:
                used.update(allowed)
            else:
                errors.append("{}:{}: {}: {}".format(rel, number, name, line))
    for k, (path, rule, code, _) in enumerate(ALLOWED):
        if k not in used:
            errors.append("{}: allow-list entry not found ({}: {}): remove it".format(path, rule, code))

    print(
        "{} files of {} folders scanned{}, {} allowed occurrences".format(
            len(files), len(SCOPE), " (src/ from the configure-time copy)" if use_overlay else "", len(ALLOWED)
        )
    )
    for e in errors:
        print("error: " + e)
    if errors:
        print("{} errors: log with UFW_DEBUG/UFW_INFO/UFW_WARN, throw with UFW_EXCEPT or UFW_ERROR, abort with "
              "UFW_FATAL or UFW_ASSERT (docs/writing_new_modules.md)".format(len(errors)))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
