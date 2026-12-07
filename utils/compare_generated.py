#!/usr/bin/env python3
"""Compare the generated code of models in two FlexibleSUSY trees.

usage: compare_generated.py <tree A> <tree B> <model>...

Compares models/<model>/ of both trees (C++ sources and headers,
make files, Mathematica and LaTeX files), ignoring the lines with the
time of generation and the random numbers in generated names
(NPointFunctions' nPoint..._<number>, Mathematica's Module symbols such
as gt$1234).  The model's own input files FlexibleSUSY.m and start.m are
not compared.  Prints the changed lines of each file (at most 6) and a
summary per model.  Exit status: 0 if all models are identical, 1 if
anything differs, 2 on wrong usage.
"""
import difflib
import os
import re
import sys

SKIP = re.compile(r"generated at|File generated|Created on|^ \* This file was generated")
RANDOM_NAMES = [
    (re.compile(r"(nPoint[A-Za-z]+_)\d+"), r"\1N"),
    (re.compile(r"\b(gt|ct|lt|j|i|k|l|m|n|p|x|y|z|g|a|b|c)\$?\d{3,}\b"), r"\1N"),
]
EXTENSIONS = (".cpp", ".hpp", ".mk", ".m", ".tex", ".inc")
INPUTS = ("FlexibleSUSY.m", "start.m")


def normalize(path):
    lines = []
    with open(path, errors="replace") as f:
        for line in f:
            if SKIP.search(line):
                continue
            for pattern, replacement in RANDOM_NAMES:
                line = pattern.sub(replacement, line)
            lines.append(line)
    return lines


def generated_files(directory):
    files = set()
    for root, _, names in os.walk(directory):
        for name in names:
            if name.endswith(EXTENSIONS) and name not in INPUTS:
                files.add(os.path.relpath(os.path.join(root, name), directory))
    return files


def compare_model(tree_a, tree_b, model):
    dir_a = os.path.join(tree_a, "models", model)
    dir_b = os.path.join(tree_b, "models", model)
    differences = 0
    for name in sorted(generated_files(dir_a) | generated_files(dir_b)):
        path_a, path_b = os.path.join(dir_a, name), os.path.join(dir_b, name)
        if not (os.path.exists(path_a) and os.path.exists(path_b)):
            print(f"{model}: only in one tree: {name}")
            differences += 1
            continue
        changed = [line for line in difflib.unified_diff(normalize(path_a), normalize(path_b), n=0)
                   if line[:1] in "+-" and not line.startswith(("+++", "---"))]
        if changed:
            differences += len(changed)
            print(f"{model}: {name}: {len(changed)} changed lines")
            for line in changed[:6]:
                print("    " + line.rstrip()[:160])
    print(f"{model}: {'identical' if differences == 0 else f'{differences} differences'}")
    return differences


def main(argv):
    if len(argv) < 3:
        print(__doc__.strip().splitlines()[2], file=sys.stderr)
        return 2
    tree_a, tree_b, *models = argv
    for tree in (tree_a, tree_b):
        for model in models:
            if not os.path.isdir(os.path.join(tree, "models", model)):
                print(f"Error: {tree}/models/{model} doesn't exist", file=sys.stderr)
                return 2
    total = sum(compare_model(tree_a, tree_b, model) for model in models)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
