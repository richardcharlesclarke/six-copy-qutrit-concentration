"""Reproduce the two integer certificates and compare their complete histograms."""

import argparse
import ast
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parent


def run(command):
    result = subprocess.run(command, cwd=SOURCE, text=True, capture_output=True, check=False)
    print(result.stdout, end="")
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="")
    result.check_returncode()
    return result.stdout


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="also run the independent NumPy checks")
    args = parser.parse_args()
    outputs = []
    with TemporaryDirectory() as build:
        for source in ("verify_all_paulis", "verify_weyl_flags"):
            print(f"\n=== {source} (C++17) ===", flush=True)
            executable = Path(build) / source
            run(["c++", "-O3", "-std=c++17", str(SOURCE / (source + ".cpp")), "-o", str(executable)])
            outputs.append(run([str(executable)]))

    top_down, bottom_up = outputs
    histogram = {}
    for score, diagonal, shifted in re.findall(r"^(\d+)\t(\d+)\t(\d+)$", top_down, re.MULTILINE):
        histogram[int(score)] = int(diagonal) + int(shifted)
    other = {3 * int(score): int(count)
             for score, count in re.findall(r"(\d+):(\d+)", bottom_up)}
    require(histogram == other, "The integer programs disagree on the root histogram.")
    require(sum(histogram.values()) == 3280 and len(histogram) == 13, "Unexpected root count.")
    maximum = max(histogram)
    require(maximum == 2268 and histogram[maximum] == 15, "Unexpected optimum or multiplicity.")
    ratio = re.search(r"Eight-sector Haar yield: (\d+) / (\d+)", top_down)
    require(ratio is not None, "Missing Haar yield.")
    mean = Fraction(int(ratio[1]), int(ratio[2]))
    require(mean == Fraction(8 * maximum, 27 * 60 * 28) == Fraction(2, 5), "Haar yield mismatch.")

    for program in ("verify_yield.py", "verify_lower_bound.py"):
        print(f"\n=== {program} ===", flush=True)
        run([sys.executable, program])
    if args.all:
        for program in ("check_projectors.py", "verify_sector_matrices.py", "check_normal_form.py"):
            print(f"\n=== {program} ===", flush=True)
            output = run([sys.executable, program])
            if program == "check_projectors.py":
                third = dict(ast.literal_eval(output.strip().splitlines()[-1]))
                require(third == histogram, "Projector check disagrees with the integer histograms.")
    print(f"\nVerified {len(histogram)} score classes, 3280 directions, Haar mean {mean}.")


if __name__ == "__main__":
    main()
