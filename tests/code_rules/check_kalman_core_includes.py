#!/usr/bin/env python3
"""Check that the Kalman core includes neither the geometry nor the tracker types (ctest kalman_core_includes).

The core of the Kalman library (src/data/tracker/kalman_engine/kalman, namespace sand::tracker::kalman) takes the field
as a sand::magnetic_field, the particle as a sand::particle and the material as a sand::material_model: it knows no
geometry and no tracker type (docs/tracker/architecture.md, layer 2). It shares the target sand_tracker_kalman_engine
with the bridge and the global, which link sand::geoinfo and the particle table, so the link no longer guarantees it:
this check does.

Every #include of a code file of the core that resolves to a file of the repository must be one of ALLOWED: the core
itself, a few headers of include/common, the field and the material types. An include that resolves to no file of the
repository (the standard library, ROOT, Boost, CLHEP, fmt, ufw, the generated common/version.h) is external and free.
An include is resolved as the compiler of the target does: a quoted path first next to the including file, then in the
include paths of the target, INCLUDE_ROOTS. Comments and string literals are blanked first (the lexer of
check_framework_logging.py). src/ comes from --overlay, a copy of its code files made at configure time, when src/ is
missing (the CI test job deletes it).

Usage: check_kalman_core_includes.py --root <repository> [--overlay <copy of the src/ code>]
"""

import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_framework_logging import CODE_EXTENSIONS, blank_comments_and_literals  # noqa: E402

#: The folder of the core, relative to the repository root.
CORE = "src/data/tracker/kalman_engine/kalman"

#: What the core may include from the repository: (file or folder relative to the root, reason). The only place where
#: the list is kept.
ALLOWED = [
    (CORE, "the core itself"),
    ("include/common/sand.h", "the vector types pos_3d, dir_3d"),
    ("include/tracker/state.h", "the state of a track on a plane"),
    ("include/common/utils/settings_checks.h", "the checks of the settings structs"),
    ("src/data/common/magnetic_field", "the field, as a sand::magnetic_field"),
    ("src/data/tracker/tracker_calibration/wire_calibration.hpp", "the calibration constants of a wire"),
    ("src/data/common/particle_table/particle.hpp", "the particle, as a sand::particle"),
    ("src/data/common/material", "the material types, sand::material_model"),
]

#: The include paths of the target sand_tracker_kalman_engine, relative to the root, in the order of the compiler: its
#: private folder, the common headers, and the parent folders of the complex data libraries it links (their PUBLIC
#: build include path, sandreco_add_complex_data in src/data/CMakeLists.txt).
INCLUDE_ROOTS = [
    "src/data/tracker/kalman_engine",
    "include",
    "include/common",
    "src/data/common",
    "src/data/tracker",
    "src/data/grain",
]

#: An #include directive of the blanked code: the directive keeps its quotes or angle brackets, the path is read from
#: the original text at the same position.
INCLUDE = re.compile(r"^[ \t]*#[ \t]*include[ \t]*([<\"])", re.MULTILINE)


def includes(text):
    """Return [(line number, quoted, include path)] of the code `text`."""
    code = blank_comments_and_literals(text)
    found = []
    for m in INCLUDE.finditer(code):
        quoted = m.group(1) == '"'
        start = m.end()
        end = text.find('"' if quoted else ">", start)
        target = text[start:end] if end >= 0 else ""
        found.append((code.count("\n", 0, m.start()) + 1, quoted, target.replace("\\", "/")))
    return found


def resolve(rel_file, quoted, target, exists):
    """Return the path relative to the root of the file an include names, or None if it is not in the repository.

    `exists(rel)` tells whether a file relative to the root exists.
    """
    candidates = []
    if quoted:
        candidates.append(os.path.normpath(os.path.join(os.path.dirname(rel_file), target)))
    candidates += [os.path.normpath(os.path.join(root, target)) for root in INCLUDE_ROOTS]
    for c in candidates:
        c = c.replace(os.sep, "/")
        if not c.startswith("..") and exists(c):
            return c
    return None


def allowed_reason(rel):
    """Return the reason of the ALLOWED entry that covers the file `rel`, or None."""
    for path, reason in ALLOWED:
        if rel == path or rel.startswith(path + "/"):
            return reason
    return None


def check_file(rel_file, text, exists):
    """Return (errors, number of includes of the repository) of one file of the core."""
    errors, internal = [], 0
    for number, quoted, target in includes(text):
        found = resolve(rel_file, quoted, target, exists)
        if found is None:
            continue
        internal += 1
        if allowed_reason(found) is None:
            errors.append("{}:{}: includes {} ({}), which is not in ALLOWED".format(rel_file, number, target, found))
    return errors, internal


#: Examples: (including file, code, files of a fake repository, expected number of errors).
EXAMPLES = [
    (CORE + "/daf.hpp", '#include "material.hpp"\n#include <vector>\n', [CORE + "/material.hpp"], 0),
    (CORE + "/daf.hpp", "#include <common/sand.h>\n", ["include/common/sand.h"], 0),
    (CORE + "/daf.hpp", "#include <geoinfo/tracker_info.hpp>\n", ["src/data/common/geoinfo/tracker_info.hpp"], 1),
    (CORE + "/daf.hpp", "#include <tracker/wire_hit.h>\n", ["include/tracker/wire_hit.h"], 1),
    (CORE + "/daf.hpp", '#include "engine.hpp"\n', ["src/data/tracker/kalman_engine/engine.hpp"], 1),
    (CORE + "/daf.hpp", "#include <kalman_engine/kalman_bridge/kalman_wire.hpp>\n",
     ["src/data/tracker/kalman_engine/kalman_bridge/kalman_wire.hpp"], 1),
    (CORE + "/daf.hpp", "// #include <tracker/wire_hit.h>\n", ["include/tracker/wire_hit.h"], 0),
    (CORE + "/daf.hpp", "#include <ufw/utils.hpp>\n", [], 0),
]


def check_examples():
    """Return the errors of the check on EXAMPLES."""
    errors = []
    for rel, code, files, expected in EXAMPLES:
        got, _ = check_file(rel, code, lambda c, files=files: c in files)
        if len(got) != expected:
            errors.append("example {!r} in {}: expected {} errors, got {}".format(code, rel, expected, got))
    return errors


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", required=True, help="repository root")
    parser.add_argument("--overlay", help="copy of the code files of src/, used when src/ is missing")
    args = parser.parse_args(argv)
    root = os.path.realpath(args.root)
    use_overlay = args.overlay is not None and not os.path.isdir(os.path.join(root, "src"))

    def base_of(rel):
        return args.overlay if use_overlay and rel.startswith("src/") else root

    def exists(rel):
        return os.path.isfile(os.path.join(base_of(rel), rel))

    core_dir = os.path.join(base_of(CORE), CORE)
    if not os.path.isdir(core_dir):
        print("error: the folder of the core {} is missing: was it moved? Update CORE".format(core_dir))
        return 1
    errors = check_examples()
    scanned, internal = 0, 0
    for dirpath, _, names in os.walk(core_dir):
        for name in sorted(names):
            if os.path.splitext(name)[1] not in CODE_EXTENSIONS:
                continue
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, base_of(CORE)).replace(os.sep, "/")
            with open(full, encoding="utf-8") as f:
                e, n = check_file(rel, f.read(), exists)
            errors += e
            scanned += 1
            internal += n
    print("{} files of the core scanned{}, {} includes of the repository".format(
        scanned, " (src/ from the configure-time copy)" if use_overlay else "", internal))
    if scanned == 0:
        errors.append("no code file in " + CORE)
    for e in errors:
        print("error: " + e)
    if errors:
        print("{} errors: the Kalman core includes neither the geometry nor the tracker types; what it may include is "
              "ALLOWED in tests/code_rules/check_kalman_core_includes.py (docs/tracker/architecture.md)".format(
                  len(errors)))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
