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

A file-count progress bar appears when standard error is a terminal.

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
import time
from typing import List, NamedTuple, Tuple


DISPLAY_DEPTH = 2
DIRECTORIES_PER_LEVEL = 10
PROGRESS_WIDTH = 24
PROGRESS_INTERVAL = 0.1  # Seconds between terminal updates.


class DirectoryFiles(NamedTuple):
    name: str
    files: List[Tuple[str, str]]
    total_files: int
    children: List['DirectoryFiles']


class DirectoryTotals(NamedTuple):
    name: str
    direct_lines: int
    total_lines: int
    total_files: int
    children: List['DirectoryTotals']


class ProgressBar:
    def __init__(self):
        self.enabled = sys.stderr.isatty()
        self.total = 0
        self.completed = 0
        self.displayed_width = 0
        self.next_update = 0.0

    def show(self, message):
        if self.enabled:
            print(f"\r{message.ljust(self.displayed_width)}",
                  end='', file=sys.stderr, flush=True)
            self.displayed_width = len(message)

    def start(self, total):
        self.total = total
        if self.enabled:
            self.render()

    def advance(self):
        self.completed += 1
        if self.enabled and (self.completed == self.total or
                             time.monotonic() >= self.next_update):
            self.render()

    def render(self):
        filled = (PROGRESS_WIDTH * self.completed // self.total
                  if self.total else PROGRESS_WIDTH)
        percent = 100 * self.completed // self.total if self.total else 100
        bar = '#' * filled + '-' * (PROGRESS_WIDTH - filled)
        self.show(f"Counting lines [{bar}] {percent:3d}% "
                  f"{self.completed:,}/{self.total:,} files")
        self.next_update = time.monotonic() + PROGRESS_INTERVAL

    def error(self, message):
        if self.displayed_width:
            print(f"\r{' ' * self.displayed_width}\r", end='', file=sys.stderr)
            self.displayed_width = 0
        print(message, file=sys.stderr)

    def finish(self):
        if self.displayed_width:
            print(file=sys.stderr, flush=True)


def print_help():
    """Print the help message."""
    print(__doc__)
    sys.exit(0)


def count_lines(file_path, progress):
    """Count the number of lines in a file."""
    try:
        with open(file_path, 'r', encoding='utf-8', errors='replace') as file:
            return sum(1 for _ in file)
    except OSError as error:
        progress.error(f"Error reading {file_path}: {error}")
        return 0


def scan_directory(directory, recursive, extensions, progress):
    """Find matching files once so the progress bar can use a fixed total."""
    files = []
    children = []

    try:
        items = sorted(os.listdir(directory))
    except OSError as error:
        progress.error(f"Error reading directory {directory}: {error}")
        items = []

    for item in items:
        item_path = os.path.join(directory, item)
        if recursive and os.path.isdir(item_path):
            child = scan_directory(item_path, recursive, extensions, progress)
            if child.total_files:
                children.append(child)
        elif os.path.isfile(item_path):
            extension = os.path.splitext(item)[1].lstrip('.').lower()
            if extension in extensions:
                files.append((item_path, extension))

    return DirectoryFiles(
        name=os.path.basename(directory),
        files=files,
        total_files=len(files) + sum(child.total_files for child in children),
        children=children,
    )


def count_directory(directory, lines_by_extension, progress):
    """Count the discovered files and roll up child line totals."""
    direct_lines = 0
    for path, extension in directory.files:
        lines = count_lines(path, progress)
        lines_by_extension[extension] += lines
        direct_lines += lines
        progress.advance()

    children = [count_directory(child, lines_by_extension, progress)
                for child in directory.children]
    return DirectoryTotals(
        name=directory.name,
        direct_lines=direct_lines,
        total_lines=direct_lines + sum(child.total_lines for child in children),
        total_files=directory.total_files,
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
    default_extensions = ['h', 'hpp', 'cpp', 'f90', 'c', 'for','cu', 'pl', 'py']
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
    progress = ProgressBar()
    try:
        progress.show("Finding matching files...")
        directory = scan_directory('.', recursive, lines_by_extension, progress)
        progress.start(directory.total_files)
        totals = count_directory(directory, lines_by_extension, progress)
    finally:
        progress.finish()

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
