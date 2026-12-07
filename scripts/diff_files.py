#!/usr/bin/env python3

import difflib
import pathlib
import sys
import os


def diff_files(path_a, path_b):
    with open(path_a, encoding="utf-8", newline=None) as f:
        a = f.read().splitlines(keepends=True)
    with open(path_b, encoding="utf-8", newline=None) as f:
        b = f.read().splitlines(keepends=True)
    return "".join(difflib.unified_diff(a, b, fromfile=path_a, tofile=path_b))


def main():
    path_a = sys.argv[1]
    path_b = sys.argv[2]

    if os.path.isfile(path_a) and os.path.isfile(path_b):
        diff = diff_files(path_a, path_b)
        if diff:
            print(diff)
        else:
            print("Files are identical.")
    elif os. path.isdir(path_a) and os.path.isdir(path_b):
        discrepancies = 0
        for file_a in pathlib.Path(path_a).glob("**/*"):
            for file_b in pathlib.Path(path_b).glob("**/*"):
                if file_a.name == file_b.name:
                    diff = diff_files(file_a.__str__(), file_b.__str__())
                    if diff:
                        discrepancies += 1
                        print(diff)
        if discrepancies == 0:
            print("All files in both directories are identical.")
        else:
            sys.exit(0)
    else:
        print("Error: Both paths must be files or directories.")
        sys.exit(1)


if __name__ == "__main__":
    main()
