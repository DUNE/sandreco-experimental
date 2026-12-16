#!/usr/bin/env python3
"""Reference configurations of the tracker chain (config/tracker/*.json): check, format, print.

A reference configuration holds every key of one module (or global) of the tracker chain with its value, unit and
justification, in one place; docs/tracker/configuration.md describes the convention. Its form:

    {
      "type" : "sand::tracker::spill_slicer",    the type of the module or of the global
      "section" : "run",                          "run" for a module, "globals" for a global
      "keys" : {                                  the keys; a group of keys is an object of keys
        "margin" : {                              a key: exactly these three members
          "value" : 10.0,                         the value of the reference configuration
          "unit" : "ns",                          its unit; "" for a number without unit, a boolean or a name
          "justification" : [ "...", "..." ]     why this value, as lines of text (JSON has no comments and no
        }                                         line continuation: the lines keep the file within 120 columns)
      }
    }

An object with a member "value" is a key, any other object a group. The values are written once, here; jobs and
tests copy them (ufw cannot include a file in a job), and the standalone test tracker_reference_configurations checks
that each reference has exactly the keys its module reads.

Usage:
  reference_config.py check <file>...    check the form and the canonical layout; exit status 1 on the first error
  reference_config.py format <file>...   rewrite in the canonical layout (2 spaces, justification lines <= 120 columns)
  reference_config.py values <file>      print the configuration block of the module (or of the global), for a job
  reference_config.py table <file>       print a Markdown table: key, value, unit, justification
  reference_config.py docs <md>...       rewrite the generated tables of Markdown pages (below)
  reference_config.py docs --check <md>...  exit status 1 if a generated table differs from its reference

A generated table of a Markdown page is the text between the lines
    <!-- reference table: <name> -->
    <!-- end of reference table -->
where <name> is a reference of the folder config/tracker of the repository (config/tracker/<name>.json).
"""
import os
import re
import json
import sys
import textwrap

WIDTH = 120
LEAF_MEMBERS = {"value", "unit", "justification"}


class FormError(Exception):
    pass


def check(ref, name):
    """Raise FormError if ref is not a reference configuration."""
    if not isinstance(ref, dict) or set(ref) != {"type", "section", "keys"}:
        raise FormError("{}: the top level must have exactly the members type, section and keys".format(name))
    if not isinstance(ref["type"], str) or not ref["type"]:
        raise FormError("{}: 'type' must be a non-empty string".format(name))
    if ref["section"] not in ("run", "globals"):
        raise FormError("{}: 'section' must be \"run\" or \"globals\"".format(name))
    if not isinstance(ref["keys"], dict):
        raise FormError("{}: 'keys' must be an object".format(name))
    for path, leaf in leaves(ref["keys"], name):
        if set(leaf) != LEAF_MEMBERS:
            raise FormError("{}: key '{}' must have exactly the members value, unit and justification".format(
                name, path))
        if not isinstance(leaf["unit"], str):
            raise FormError("{}: the unit of '{}' must be a string".format(name, path))
        j = leaf["justification"]
        if not isinstance(j, list) or not j or not all(isinstance(x, str) and x.strip() for x in j):
            raise FormError("{}: the justification of '{}' must be a non-empty array of non-empty strings".format(
                name, path))


def leaves(group, name, prefix=""):
    """Yield (dotted path, key object) of every key of a group, in the order of the file."""
    for k, v in group.items():
        path = prefix + k
        if not isinstance(v, dict):
            raise FormError("{}: '{}' must be a key (an object with a value) or a group (an object)".format(name, path))
        if "value" in v:
            yield path, v
        else:
            if not v:
                raise FormError("{}: the group '{}' is empty".format(name, path))
            yield from leaves(v, name, path + ".")


def values(group):
    """The configuration block of a group: the values only."""
    return {k: (v["value"] if "value" in v else values(v)) for k, v in group.items()}


def dump_value(v):
    return json.dumps(v)


def format_ref(ref):
    """The canonical text of a reference configuration."""
    out = ["{", '  "type" : {},'.format(json.dumps(ref["type"])),
           '  "section" : {},'.format(json.dumps(ref["section"])), '  "keys" : {']

    def group(g, indent):
        items = list(g.items())
        for n, (k, v) in enumerate(items):
            comma = "," if n + 1 < len(items) else ""
            pad = " " * indent
            if "value" in v:
                out.append('{}{} : {{'.format(pad, json.dumps(k)))
                out.append('{}  "value" : {},'.format(pad, dump_value(v["value"])))
                out.append('{}  "unit" : {},'.format(pad, json.dumps(v["unit"])))
                out.append('{}  "justification" : ['.format(pad))
                text = " ".join(x.strip() for x in v["justification"])
                # Room for the indentation, the quotes and the comma
                lines = textwrap.wrap(text, WIDTH - (indent + 4) - 3, break_long_words=False, break_on_hyphens=False)
                for m, line in enumerate(lines):
                    out.append('{}    {}{}'.format(pad, json.dumps(line), "," if m + 1 < len(lines) else ""))
                out.append('{}  ]'.format(pad))
                out.append('{}}}{}'.format(pad, comma))
            else:
                out.append('{}{} : {{'.format(pad, json.dumps(k)))
                group(v, indent + 2)
                out.append('{}}}{}'.format(pad, comma))

    group(ref["keys"], 4)
    out += ["  }", "}"]
    return "\n".join(out) + "\n"


def table(ref):
    rows = ["| Key | Value | Unit | Justification |", "|---|---|---|---|"]
    for path, leaf in leaves(ref["keys"], ref["type"]):
        just = " ".join(x.strip() for x in leaf["justification"]).replace("|", "\\|")
        rows.append("| `{}` | {} | {} | {} |".format(path, dump_value(leaf["value"]), leaf["unit"] or "-", just))
    return "\n".join(rows) + "\n"


REFERENCE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config", "tracker")
TABLE_BLOCK = re.compile(r"^(<!-- reference table: ([A-Za-z0-9_]+) -->\n)(.*?)^(<!-- end of reference table -->)$",
                         re.S | re.M)
TABLE_START = re.compile(r"^<!-- reference table: .* -->$", re.M)


def with_tables(text, page):
    """The Markdown text with each generated table rewritten from its reference."""
    def table_of(m):
        ref = load(os.path.join(REFERENCE_DIR, m.group(2) + ".json"))
        return m.group(1) + table(ref) + m.group(4)
    out = TABLE_BLOCK.sub(table_of, text)
    if TABLE_START.search(TABLE_BLOCK.sub("", text)):
        raise FormError("{}: a reference table without its end line".format(page))
    return out


def docs(pages, check_only):
    """Rewrite (or check) the generated tables of the pages."""
    for page in pages:
        with open(page) as f:
            text = f.read()
        new = with_tables(text, page)
        if new == text:
            continue
        if check_only:
            raise FormError("{}: a reference table differs from config/tracker, run 'reference_config.py docs'".format(
                page))
        with open(page, "w") as f:
            f.write(new)


def load(path):
    with open(path) as f:
        ref = json.load(f)
    check(ref, path)
    return ref


def main(argv):
    if len(argv) < 3 or argv[1] not in ("check", "format", "values", "table", "docs"):
        sys.stderr.write(__doc__)
        return 2
    cmd, files = argv[1], argv[2:]
    try:
        if cmd == "check":
            for f in files:
                with open(f) as text:
                    if text.read() != format_ref(load(f)):
                        raise FormError("{}: not in the canonical layout, run 'reference_config.py format'".format(f))
        elif cmd == "format":
            for f in files:
                text = format_ref(load(f))
                with open(f, "w") as out:
                    out.write(text)
        elif cmd == "values":
            ref = load(files[0])
            sys.stdout.write(json.dumps({ref["type"]: values(ref["keys"])}, indent=2) + "\n")
        elif cmd == "docs":
            check_only = files[0] == "--check"
            docs(files[1:] if check_only else files, check_only)
        else:
            sys.stdout.write(table(load(files[0])))
    except (FormError, ValueError, OSError) as e:
        sys.stderr.write("error: {}\n".format(e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
