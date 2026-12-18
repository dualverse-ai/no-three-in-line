#!/usr/bin/env python3
"""Check the exact witness and compare full replays without timing fields."""

import argparse
from fractions import Fraction
from itertools import zip_longest
from math import gcd
from pathlib import Path
import re


REPLAYS = Path(__file__).resolve().parent
HEADER = (96, 17, 1, 4, 1, 100000, 1000000)
TIMING = rb"(?:elapsed_ns [0-9]+|elapsed_s [0-9]+(?:\.[0-9]+)?|ms/tri [0-9]+(?:\.[0-9]+)?)"
TIMING_LINE = re.compile(TIMING + rb"(?:\r?\n)?")
TIMING_FIELD = re.compile(rb" " + TIMING + rb"(?= |\r?\n|\Z)")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_value(label, actual, expected):
    require(actual == expected, f"{label}: got {actual}, expected {expected}")
    print(f"PASS {label}: {actual}")


def line_load(field, a, b, q, size, scale):
    """Integrate in exact grid coordinates along ay-bx=q.

    Axis offsets are strip indices, as in the C++ verifier. For other
    directions, split at every vertical or horizontal grid crossing and
    evaluate the density at the midpoint of each resulting segment.
    """
    require(gcd(a, b) == 1, "direction must be primitive")
    if a == 0:
        return Fraction(sum(field[q]), size * scale)
    if b == 0:
        return Fraction(sum(row[q] for row in field), size * scale)

    crossings = {Fraction(x) for x in range(size + 1)}
    crossings.update(Fraction(a * y - q, b) for y in range(size + 1))

    def y_at(x):
        return (q + b * x) / a

    ordered = sorted(x for x in crossings if 0 <= x <= size and 0 <= y_at(x) <= size)
    total = Fraction(0)
    for left, right in zip(ordered, ordered[1:]):
        x = (left + right) / 2
        y = y_at(x)
        i, j = x.numerator // x.denominator, y.numerator // y.denominator
        total += Fraction(field[i][j], scale) * (right - left) / (size * abs(a))
    return total


def check_certificate(path):
    rows = [list(map(int, line.split())) for line in path.read_text(encoding="ascii").splitlines()]
    require(rows and tuple(rows[0]) == HEADER, "incorrect certificate header")
    size, prime, a0, b0, seeds, scale, _ = HEADER
    require(len(rows) == 3 * size + 2, "incorrect certificate row count")
    x0 = rows[1:1 + size]
    r1 = rows[1 + size:1 + 2 * size]
    t96 = rows[1 + 2 * size:]
    for label, field in (("x0", x0), ("r1", r1), ("t96", t96)):
        require(all(len(row) == len(field) for row in field), f"{label}: incorrect row width")
        require(all(field[i][j] == field[j][i]
                    for i in range(len(field)) for j in range(i)),
                f"{label}: transpose symmetry failed")
    require(all(value >= 0 for field in (x0, r1) for row in field for value in row),
            "negative density")
    print("PASS header, nonnegative densities and exact transpose symmetry")

    triangles = 0
    for i in range(size):
        for j in range(size):
            sw, ne = t96[i][j], t96[i + 1][j + 1]
            for third in (t96[i + 1][j], t96[i][j + 1]):
                require(not sw == ne == third, f"flat clock triangle in cell {(i, j)}")
                triangles += 1
    check_value("non-flat clock triangles", triangles, 18432)

    mass0 = Fraction(sum(map(sum, x0)), size * size * scale)
    mass1 = Fraction(sum(map(sum, r1)), size * size * scale)
    check_value("Stage 0 mass", mass0, Fraction(134946167, 921600000))
    check_value("Stage 1 mass", mass1, Fraction(327597083, 230400000))
    check_value("Total mass", mass0 + mass1, Fraction(1445334499, 921600000))

    combined = [[a + b for a, b in zip(row0, row1)] for row0, row1 in zip(x0, r1)]
    witnesses = (
        ("Stage 0 mono", x0, 3, -5, 175, Fraction(prime, seeds), Fraction(287838628, 144000000)),
        ("Stage 1 mono", r1, 4, -1, 91, Fraction(prime, prime - seeds), Fraction(340845733, 614400000)),
        ("Balanced", combined, 1, 0, 95, Fraction(1), Fraction(19192320, 9600000)),
        ("Balanced", combined, 0, 1, 95, Fraction(1), Fraction(19192320, 9600000)),
    )
    for label, field, a, b, q, weight, expected in witnesses:
        require(((a0 * a + b0 * b) % prime == 0) == (label != "Balanced"),
                f"incorrect direction classification for {(a, b)}")
        load = weight * line_load(field, a, b, q, size, scale)
        check_value(f"{label} line {(a, b, q)}", load, expected)
        require(load < 2, "line load is not below 2")

    # Transpose symmetry gives equal row- and column-maximum sums. At
    # height h, each strip contributes at most max(field)/(size*scale*h).
    tails = (
        ("Stage 0 mono", x0, 41, Fraction(prime, seeds), Fraction(207385074, 393600000)),
        ("Stage 1 mono", r1, 41, Fraction(prime, prime - seeds), Fraction(785628871, 6297600000)),
        ("Balanced", combined, 9, Fraction(1), Fraction(54955095, 86400000)),
    )
    for label, field, height, weight, expected in tails:
        tail = weight * Fraction(sum(map(max, field)), size * scale * height)
        check_value(f"{label} infinite tail", tail, expected)
        require(tail < 2, "tail bound is not below 2")


def non_timing_lines(path):
    return [TIMING_FIELD.sub(b"", line)
            for line in path.read_bytes().splitlines(keepends=True)
            if not TIMING_LINE.fullmatch(line)]


def compare_replay(path):
    reference = non_timing_lines(REPLAYS / "cert_full_replay.log")
    actual = non_timing_lines(path)
    for number, (expected, observed) in enumerate(zip_longest(reference, actual), 1):
        require(expected == observed, f"replay differs at non-timing line {number}: "
                                      f"expected {expected!r}, got {observed!r}")
    require(reference and reference[-1] == b"PASS lattice\n", "missing final PASS lattice")
    require(any(line.startswith(b"triangles 9794528 leaves 7493352 max_D 4096 remaining 0 ")
                for line in reference), "missing complete triangle certification")
    print(f"PASS non-timing replay identity: {path.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=REPLAYS.parent / "m85_p17_cert_final_96.dat")
    parser.add_argument("--compare-replay", type=Path, metavar="LOG",
                        help="compare a fresh full replay with the pinned reference")
    args = parser.parse_args()
    try:
        if args.compare_replay is not None:
            compare_replay(args.compare_replay)
        else:
            check_certificate(args.data)
            compare_replay(REPLAYS / "h4_ubsan_32t_replay.log")
            print("PASS independent spot check")
    except (ValueError, OSError) as error:
        parser.exit(1, f"FAIL: {error}\n")


if __name__ == "__main__":
    main()
