#!/usr/bin/env python3
"""Regenerate the table of contents of a markdown file (default README.md).

The table of contents is written between the lines

    <!-- toc -->
    <!-- tocstop -->

and lists the ## and ### headings below it (the # title is left out).
Headings inside fenced code blocks and HTML comments are ignored. The links use GitHub's
heading anchors, which Doxygen also uses (MARKDOWN_ID_STYLE = GITHUB).

Usage: update_readme_toc.py [file]   (exit status 0; prints whether it changed)
       update_readme_toc.py --check [file]   (exit status 1 if out of date)
"""

import re
import sys
import unicodedata

START = "<!-- toc -->"
END = "<!-- tocstop -->"
MIN_LEVEL, MAX_LEVEL = 2, 3


def strip_html(text):
    """The text without inline HTML comments and tags."""
    return re.sub(r"<!--.*?-->|</?[A-Za-z][^>]*>", "", text)


def anchor(title, seen):
    """GitHub's anchor for a heading, as github-slugger makes it: a repeated
    anchor gets -1, -2, ..., skipping any anchor already taken (so after
    Running, Running and Running-1 the last one is running-1-1)."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)  # links -> text
    text = strip_html(text)  # GitHub keeps the spaces around it: "b-"
    text = re.sub(r"[`*]", "", text).lower()
    # GitHub also drops superscript and subscript digits and fractions
    # (Unicode category No: g²μ -> gμ), which Python's \w keeps
    text = "".join(c for c in text if unicodedata.category(c) != "No")
    base = slug = re.sub(r"[^\w\- ]", "", text).replace(" ", "-")
    while slug in seen:
        seen[base] += 1
        slug = f"{base}-{seen[base]}"
    seen[slug] = 0
    return slug


def text_lines(lines):
    """(index, line) of the lines that are markdown text: not inside a
    fenced code block or an HTML comment, and not a fence line.

    A fence opens on a line starting (after at most 3 spaces) with ``` or
    ~~~; a backtick fence may not have a backtick in the rest of its line
    (```x``` is inline code). It closes on a line of the same character,
    at least as long, followed by nothing but whitespace. An HTML comment
    starts on a line beginning with <!-- and ends on the line with -->;
    a one-line comment such as the markers is itself returned."""
    fence = comment = None
    for i, line in enumerate(lines):
        if fence is not None:
            m = re.match(r" {0,3}(`{3,}|~{3,})\s*$", line)
            if (m and m.group(1)[0] == fence[0]
                    and len(m.group(1)) >= len(fence)):
                fence = None
            continue
        if comment:
            comment = "-->" not in line
            continue
        m = re.match(r" {0,3}(`{3,}|~{3,})(.*)$", line)
        if m and not (m.group(1)[0] == "`" and "`" in m.group(2)):
            fence = m.group(1)
            continue
        if re.match(r" {0,3}<!--", line):
            comment = "-->" not in line.split("<!--", 1)[1]
        yield i, line


def heading(line):
    """(level, title) if the line is an ATX heading, otherwise None."""
    m = re.match(r" {0,3}(#{1,6})\s+(.*?)(\s+#+)?\s*$", line)
    return (len(m.group(1)), m.group(2)) if m else None


def build_toc(lines, start, end):
    """The list of the ## and ### headings below line `end`. The headings
    above line `start` are not listed, but they take anchors too."""
    seen, toc = {}, []
    for i, line in text_lines(lines):
        h = heading(line)
        if h is None or start <= i <= end:
            continue
        level, title = h
        slug = anchor(title, seen)  # every heading counts for duplicates
        if i > end and MIN_LEVEL <= level <= MAX_LEVEL:
            indent = "  " * (level - MIN_LEVEL)
            text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)
            text = " ".join(strip_html(text).split())
            toc.append(f"{indent}- [{text}](#{slug})")
    return toc


def main():
    args = sys.argv[1:]
    check = "--check" in args
    args = [a for a in args if a != "--check"]
    path = args[0] if args else "README.md"

    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    # the first marker lines outside code blocks (an example of the
    # markers in a code block is not taken for them)
    text = [(i, line.strip()) for i, line in text_lines(lines)]
    start = next((i for i, l in text if l == START), None)
    end = next((i for i, l in text if l == END), None)
    if start is None or end is None:
        sys.exit(f"{path}: the markers {START} and {END} were not found")
    if end < start:
        sys.exit(f"{path}: {END} comes before {START}")

    toc = build_toc(lines, start, end)
    new = lines[: start + 1] + [""] + toc + [""] + lines[end:]
    if new == lines:
        print(f"{path}: table of contents is up to date")
        return
    if check:
        sys.exit(f"{path}: table of contents is out of date; run "
                 f"'python3 .github/scripts/update_readme_toc.py {path}' "
                 f"and commit {path}")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(new))
    print(f"{path}: table of contents updated")


if __name__ == "__main__":
    main()
