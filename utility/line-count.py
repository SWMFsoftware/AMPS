#!/usr/bin/env python3
"""
Line Counter Script

Count lines in matching files and report totals by extension and directory.
By default, search the current directory for .h, .cpp, .f90, .c, .for, .pl,
and .py files.

The directory report shows the ten largest directories with matching files
at each of the first two levels below the scan root. Each row shows the total
for the directory and its scanned descendants, with the count from files
directly in that directory in parentheses.

Usage:
    python3 line-count.py [options]

Options:
    -h, -help     Show this help message and exit
    -r            Recursively search through subdirectories
    -e EXT1,EXT2  Specify file extensions to search (comma-separated, without dots)
                  Example: -e py,txt,cpp
"""

import os
import sys
from typing import List, NamedTuple


DISPLAY_DEPTH = 2
DIRECTORIES_PER_LEVEL = 10


class DirectoryTotals(NamedTuple):
    name: str
    direct_lines: int
    total_lines: int
    total_files: int
    children: List['DirectoryTotals']


def print_help():
    """Print the help message."""
    print(__doc__)
    sys.exit(0)


def count_lines(file_path):
    """Count the number of lines in a file."""
    try:
        with open(file_path, 'r', encoding='utf-8', errors='replace') as file:
            return sum(1 for _ in file)
    except OSError as error:
        print(f"Error reading {file_path}: {error}", file=sys.stderr)
        return 0


def scan_directory(directory, recursive, lines_by_extension):
    """Count matching files and roll up child totals into the parent."""
    direct_lines = 0
    direct_files = 0
    children = []

    try:
        items = sorted(os.listdir(directory))
    except OSError as error:
        print(f"Error reading directory {directory}: {error}", file=sys.stderr)
        items = []

    for item in items:
        item_path = os.path.join(directory, item)
        if recursive and os.path.isdir(item_path):
            child = scan_directory(item_path, recursive, lines_by_extension)
            if child.total_files:
                children.append(child)
        elif os.path.isfile(item_path):
            extension = os.path.splitext(item)[1].lstrip('.').lower()
            if extension in lines_by_extension:
                lines = count_lines(item_path)
                lines_by_extension[extension] += lines
                direct_lines += lines
                direct_files += 1

    return DirectoryTotals(
        name=os.path.basename(directory),
        direct_lines=direct_lines,
        total_lines=direct_lines + sum(child.total_lines for child in children),
        total_files=direct_files + sum(child.total_files for child in children),
        children=children,
    )


def print_directory_total(path, directory, indent=''):
    print(f"{indent}{path}/  {directory.total_lines:,} "
          f"({directory.direct_lines:,} here)")


def print_directory_tree(directory):
    """Rank each displayed depth by total lines, breaking ties by path."""
    print_directory_total(directory.name, directory)
    level = [(directory.name, directory)]
    for depth in range(1, DISPLAY_DEPTH + 1):
        level = [
            (f"{path}/{child.name}", child)
            for path, parent in level
            for child in parent.children
        ]
        if not level:
            break

        # Keep the full level so the next ranking can include every parent.
        ranked = sorted(level, key=lambda entry: (-entry[1].total_lines, entry[0]))
        print(f"  Level {depth}")
        for path, totals in ranked[:DIRECTORIES_PER_LEVEL]:
            print_directory_total(path, totals, indent='    ')


def main():
    # Default file extensions to search for
    default_extensions = ['h', 'cpp', 'f90', 'c', 'for', 'pl', 'py']
    extensions = default_extensions
    recursive = False

    # Parse command line arguments
    i = 1
    while i < len(sys.argv):
        arg = sys.argv[i]
        if arg in ['-h', '-help']:
            print_help()
        elif arg == '-r':
            recursive = True
        elif arg == '-e' and i + 1 < len(sys.argv):
            extensions = sys.argv[i + 1].split(',')
            i += 1
        elif arg == '-e':
            print("Error: No extensions provided after -e flag.")
            print_help()
        else:
            print(f"Unknown argument: {arg}")
            print_help()
        i += 1

    lines_by_extension = {ext.lower().lstrip('.'): 0 for ext in extensions}
    totals = scan_directory('.', recursive, lines_by_extension)

    print("Summary")
    print(f"Total files processed: {totals.total_files:,}")
    print(f"Total lines counted: {totals.total_lines:,}")

    print("\nLines by extension")
    for extension, lines in lines_by_extension.items():
        label = f".{extension}" if extension else "(no extension)"
        print(f"  {label}  {lines:,}")

    print("\nDirectory tree (total lines, including scanned subdirectories)")
    print_directory_tree(totals)


if __name__ == "__main__":
    main()
