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


def names_set(files_iterator):
    return {file.name for file in files_iterator}


def main():
    path_a = sys.argv[1]
    path_b = sys.argv[2]

    if os.path.isfile(path_a) and os.path.isfile(path_b):
        diff = diff_files(path_a, path_b)
        if diff:
            print(diff)
            sys.exit(1)
        else:
            print("Files are identical.")
            sys.exit(0)

    if not (os. path.isdir(path_a) and os.path.isdir(path_b)):
        print("Error: Both paths must be files or directories.")
        sys.exit(1)

    files_a = sorted(list(pathlib.Path(path_a).glob("**/*")))
    files_b = sorted(list(pathlib.Path(path_b).glob("**/*")))

    file_names_a = names_set(files_a)
    file_names_b = names_set(files_b)

    if file_names_a != file_names_b:
        print(
            "Error: The provided folders contain differently named files.")
        print(1, path_a)
        print(file_names_a)
        print(80*'~')
        print(2, path_b)
        print(file_names_b)
        sys.exit(1)

    discrepancies = 0
    for file_a, file_b in zip(sorted(files_a), sorted(files_b)):
        diff = diff_files(file_a.__str__(), file_b.__str__())
        if diff:
            discrepancies += 1
            print(diff)

    if discrepancies == 0:
        print("All files in both directories are identical.")
    else:
        sys.exit(0)


if __name__ == "__main__":
    main()
