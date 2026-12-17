#!/usr/bin/env python3
"""Regenerate the table of contents of a markdown file (default README.md).

The table of contents is written between the lines

    <!-- toc -->
    <!-- tocstop -->

and lists the ## and ### headings below it (the # title is left out).
Headings inside fenced code blocks are ignored. The links use GitHub's
heading anchors, which Doxygen also uses (MARKDOWN_ID_STYLE = GITHUB).

Usage: update_readme_toc.py [file]   (exit status 0; prints whether it changed)
       update_readme_toc.py --check [file]   (exit status 1 if out of date)
"""

import re
import sys

START = "<!-- toc -->"
END = "<!-- tocstop -->"
MIN_LEVEL, MAX_LEVEL = 2, 3


def anchor(title, seen):
    """GitHub's anchor for a heading; repeated anchors get -1, -2, ..."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)  # links -> text
    text = re.sub(r"[`*]", "", text).strip().lower()
    slug = re.sub(r"[^\w\- ]", "", text).replace(" ", "-")
    n = seen.get(slug, 0)
    seen[slug] = n + 1
    return slug if n == 0 else f"{slug}-{n}"


def build_toc(lines):
    toc, seen, fence = [], {}, None
    for line in lines:
        m = re.match(r"\s*(`{3,}|~{3,})", line)
        if m:
            if fence is None:
                fence = m.group(1)
            elif m.group(1).startswith(fence):
                fence = None
            continue
        if fence is not None:
            continue
        m = re.match(r"(#{1,6})\s+(.*?)\s*#*\s*$", line)
        if not m:
            continue
        level, title = len(m.group(1)), m.group(2)
        slug = anchor(title, seen)  # every heading counts for duplicates
        if MIN_LEVEL <= level <= MAX_LEVEL:
            indent = "  " * (level - MIN_LEVEL)
            text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)
            toc.append(f"{indent}- [{text}](#{slug})")
    return toc


def main():
    args = sys.argv[1:]
    check = "--check" in args
    args = [a for a in args if a != "--check"]
    path = args[0] if args else "README.md"

    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    try:
        start, end = lines.index(START), lines.index(END)
    except ValueError:
        sys.exit(f"{path}: the markers {START} and {END} were not found")
    if end < start:
        sys.exit(f"{path}: {END} comes before {START}")

    toc = build_toc(lines[end + 1:])
    new = lines[: start + 1] + [""] + toc + [""] + lines[end:]
    if new == lines:
        print(f"{path}: table of contents is up to date")
        return
    if check:
        sys.exit(f"{path}: table of contents is out of date; "
                 f"run {sys.argv[0]} to update it")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(new))
    print(f"{path}: table of contents updated")


if __name__ == "__main__":
    main()
