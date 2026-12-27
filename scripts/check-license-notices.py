# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Vallés Puig, Ramon

"""Check tracked sources from the repository root, including examples and CI."""
import os
from pathlib import Path
import re
import subprocess
import sys

# New languages must declare their line-comment syntax before entering the tree.
COMMENTS = {".rs": "//", ".py": "#", ".sh": "#", ".yml": "#", ".yaml": "#"}
NON_CODE = {".md", ".toml", ".lock", ".json"}
METADATA = {".gitignore", ".gitmodules", "LICENSE"}


def check(path):
    with path.open("rb") as source:
        first = source.readline()
        # A Rust inner attribute (#![...]) is code, not an interpreter line.
        script = re.match(rb"^#![ \t]*/", first) is not None
        if script:
            first = source.readline()
        second = source.readline()

    prefix = COMMENTS.get(path.suffix)
    if prefix is None:
        if script:
            prefix = "#"
        elif path.suffix in NON_CODE or path.name in METADATA:
            return None
        else:
            return "unclassified file, declare its comment syntax or non-code format"

    if first.rstrip(b"\r\n") != f"{prefix} SPDX-License-Identifier: AGPL-3.0-only".encode():
        return "expected AGPL-3.0-only SPDX notice at the start of the file"
    if not re.fullmatch(
        re.escape(prefix.encode()) + rb" Copyright \(C\) [0-9]{4}(?:-[0-9]{4})? \S.*",
        second.rstrip(b"\r\n"),
    ):
        return "expected copyright year and holder immediately after SPDX notice"
    return None


def main():
    entries = subprocess.check_output(["git", "ls-files", "--stage", "-z"])
    failures = 0
    for entry in entries.split(b"\0"):
        if not entry:
            continue
        metadata, name = entry.split(b"\t", 1)
        if metadata.startswith((b"160000 ", b"120000 ")):
            continue  # Submodules and symbolic links have no source blob here.
        path = Path(os.fsdecode(name))
        error = check(path)
        if error:
            print(f"{str(path)!r}: {error}", file=sys.stderr)
            failures += 1
    return int(failures != 0)


if __name__ == "__main__":
    sys.exit(main())
