#!/usr/bin/env python3
"""Edit CHANGELOG.md for a release. The release workflows call it.

    changelog.py release <version>          name the section Unreleased after the version, with the date
    changelog.py section <version>          print the text of one version
    changelog.py merge-back <released file> add the released version, and keep under Unreleased only
                                            the entries that it does not hold

Each command works on CHANGELOG.md in the current folder.
"""
import datetime
import re
import sys
from pathlib import Path

UNRELEASED = "Unreleased"


def split(text):
    """Return the text before the first section and a list of (name, heading, body)."""
    start, *sections = re.split(r"^(?=## )", text, flags=re.M)
    parts = []
    for section in sections:
        heading, _, body = section.partition("\n")
        parts.append((heading[3:].split()[0], heading, body))
    return start, parts


def join(start, parts):
    return start + "".join(f"{heading}\n{body}" for _, heading, body in parts)


def find(parts, name):
    for part in parts:
        if part[0] == name:
            return part
    raise SystemExit(f"CHANGELOG.md has no section {name}")


def release(text, version, date):
    start, parts = split(text)
    if not find(parts, UNRELEASED)[2].strip():
        raise SystemExit("the section Unreleased of CHANGELOG.md is empty")
    if any(name == version for name, _, _ in parts):
        raise SystemExit(f"CHANGELOG.md already has a section {version}")
    return join(start, [(version, f"## {version} ({date})", body) if name == UNRELEASED else (name, heading, body)
                        for name, heading, body in parts])


def merge_back(develop, released):
    start, parts = split(develop)
    present = {name for name, _, _ in parts}
    new = [part for part in split(released)[1] if part[0] not in present | {UNRELEASED}]
    done = {line for _, _, body in new for line in body.splitlines() if not line.startswith("#")}
    unreleased = next((body for name, _, body in parts if name == UNRELEASED), "")
    kept, headings = [], []
    for line in unreleased.splitlines():
        if line.startswith("#"):  # written when an entry follows
            level = len(line.split()[0])
            headings = [h for h in headings if len(h.split()[0]) < level] + [line]
        elif line.strip() and line not in done:
            for heading in headings:
                kept += ["", heading]
            if headings or not kept:
                kept.append("")
            headings = []
            kept.append(line)
    old = [part for part in parts if part[0] != UNRELEASED]
    return join(start, [(UNRELEASED, f"## {UNRELEASED}", "\n".join([*kept, "", ""])), *new, *old])


def main(command, argument):
    file = Path("CHANGELOG.md")
    text = file.read_text(encoding="utf-8")
    if command == "release":
        today = datetime.datetime.now(datetime.timezone.utc).date()
        file.write_text(release(text, argument, today), encoding="utf-8")
    elif command == "section":
        print(find(split(text)[1], argument)[2].strip())
    elif command == "merge-back":
        file.write_text(merge_back(text, Path(argument).read_text(encoding="utf-8")), encoding="utf-8")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
