"""Verify Stage 80Q with python3 -I -S verify_pillar1_quad.py.

The density is indexed by x then y, with half-open cells except at 1.
In either slope chart, the second level root partitions the line into
two outer earlier tails. Endpoints have zero line measure. Line arclength
squared introduces (1+m*m), which cancels the angular Jacobian, so the
kernel is 3/pi**2 times the integral of squared projected masses in both
charts. The isolated axis and the chart endpoints have zero angle measure.
"""

import argparse
from fractions import Fraction
import json
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

HERE = Path(__file__).resolve().parent
K_SCALE = 10**9
TARGET = Fraction(499, 500)
MU_TARGET = Fraction(399, 200)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def atan_bounds(q):
    terms = [Fraction((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(12)]
    return sum(terms), sum(terms[:-1])


def check_constants():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c
    require(0 < pi_lo <= pi_hi, "Invalid Machin bounds")
    require(Fraction(30396354, 10**8) <= 3/pi_hi**2, "Invalid kernel lower multiplier")
    require(Fraction(30396357, 10**8) >= 3/pi_lo**2, "Invalid kernel upper multiplier")


def read_density(path):
    table = json.loads(path.read_text(encoding="ascii"))
    side, denom, rho = table["M"], table["denominator"], table["numerators"]
    require(type(side) is int and side in (20, 24), "Expected M=20 or M=24")
    require(type(denom) is int and 1 <= denom <= 100_000, "Invalid denominator")
    require(isinstance(rho, list) and len(rho) == side and
            all(isinstance(row, list) and len(row) == side for row in rho),
            "Invalid square density table")
    require(all(type(v) is int and 0 <= v <= 8*denom for row in rho for v in row),
            "Expected integer numerators with density in [0, 8]")
    require(all(rho[i][j] == rho[j][i] for i in range(side) for j in range(i)),
            "Expected transpose symmetry")
    return side, denom, rho


def primitive_loads(side, denom, rho):
    """Sweep affine intercept intervals at all grid-corner breakpoints."""
    cap = Fraction(max(map(max, rho)), denom)
    height = max(1, cap.numerator // cap.denominator)
    maxima = [Fraction(0)] * height
    # Axis lines, including grid-aligned lines, use a single strip.
    maxima[0] = Fraction(max(map(sum, rho)), side*denom)
    for a in range(1, height+1):
        for r in range(1, a+1):
            if gcd(a, r) != 1:
                continue
            # Transpose and direction reversal reduce to (a, +/-r), 1<=r<=a.
            # In cell units write a*y-r*x=c. Every grid-corner c is integer.
            # Traversing with r*x as parameter gives integer lengths.
            for reflected in (False, True):
                highest = 0
                for c in range(-side*r+1, side*a):
                    start, stop = max(0, -c), min(side*r, side*a-c)
                    i, j = start//r, (start+c)//a
                    mass = 0
                    while start < stop:
                        x_edge, y_edge = (i+1)*r, (j+1)*a-c
                        end = min(stop, x_edge, y_edge)
                        mass += (end-start)*rho[i][side-1-j if reflected else j]
                        start = end
                        i += end == x_edge
                        j += end == y_edge
                    highest = max(highest, mass)
                maxima[a-1] = max(maxima[a-1], Fraction(highest, side*a*r*denom))
    # Project onto the dominant coordinate to bound all higher directions.
    tail = cap / (height+1)
    require(tail < 1, "Primitive tail cutoff is too low")
    return maxima, tail


def compile_enclosure(side, binary, **kwargs):
    subprocess.run(["cc", "-std=c11", "-O3", "-fopenmp", "-Wall", "-Wextra",
                    "-Werror", f"-DN={side}", str(HERE / "pillar1_quad_enclose.c"),
                    "-o", str(binary)], check=True, **kwargs)


def evaluate(binary, denom, rho, points=None, timeout=None):
    data = [str(denom), *[str(n) for row in rho for n in row]]
    mode = "cover"
    if points is not None:
        mode = "points"
        data.extend((str(len(points)), *(str(k) for p in points for k in p)))
    result = subprocess.run([str(binary), mode], input=" ".join(data), text=True,
                            capture_output=True, timeout=timeout)
    require(result.returncode == 0, result.stderr.strip() or "Interval helper failed")
    return [tuple(map(int, line.split())) for line in result.stdout.splitlines()]


def verify(path, seconds):
    start = monotonic()
    check_constants()
    side, denom, rho = read_density(path)
    mass = Fraction(sum(map(sum, rho)), side**2 * denom)
    require(mass >= Fraction(153, 100), f"Mass {mass} is below 1.530")
    maxima, tail = primitive_loads(side, denom, rho)
    maximum = max(maxima)
    require(tail < maximum, "Tail bound does not isolate the exact maximum")
    require(maximum <= MU_TARGET, f"Primitive load {maximum} exceeds {MU_TARGET}")
    print(f"c0 = {mass} ({float(mass):.9f}), max mu = {maximum} ({float(maximum):.9f})",
          flush=True)

    def left():
        available = seconds - (monotonic() - start)
        require(available > 0, "Verification budget exhausted")
        return available

    with TemporaryDirectory(prefix="stage80q_verify_") as tmp:
        binary = Path(tmp) / "enclose"
        compile_enclosure(side, binary, timeout=left())
        q = side * 2**22
        corner = (q, q)
        ((lo, _),) = evaluate(binary, 10, [[13]*side for _ in range(side)],
                              [corner], timeout=left())
        uniform = Fraction(lo, K_SCALE)
        require(uniform > 1, "Uniform negative control unresolved")
        # Include the corner and a deterministic boundary sweep for the
        # scaled witness. Homogeneity gives the exact rational scale factor.
        witnesses = [corner] + [(q*i//(4*side), q) for i in range(4*side)]
        bounds = evaluate(binary, denom, rho, witnesses, timeout=left())
        idx = max(range(len(bounds)), key=lambda i: bounds[i][0])
        scaled = Fraction(bounds[idx][0], K_SCALE) * (Fraction(39, 25)/mass)**2
        require(scaled > 1, "Scaled negative control unresolved")
        started_cover = monotonic()
        ((ticks, boxes, leaves, depth),) = evaluate(binary, denom, rho, timeout=left())
        cover_seconds = monotonic() - started_cover
    bound = Fraction(ticks, K_SCALE)
    require(0 <= bound <= TARGET, f"Global kernel upper bound {bound} exceeds {TARGET}")
    return {
        "M": side, "denominator": denom, "c0": str(mass), "max_mu": str(maximum),
        "max_mu_by_height": list(map(str, maxima)), "H_cut": len(maxima),
        "primitive_tail_upper": str(tail), "sup_K_upper": str(bound),
        "xi_lower": str(2 - maximum), "eta_lower": str(1 - bound),
        "boxes": boxes, "leaves": leaves, "max_depth": depth,
        "cover_seconds": round(cover_seconds, 3), "verification_seconds": round(monotonic()-start, 3),
        "controls": {
            "uniform_1.30": {"point": ["1", "1"], "K_lower": str(uniform), "rejected": True},
            "scaled_1.56": {"point": [str(Fraction(k, q)) for k in witnesses[idx]],
                            "K_lower": str(scaled), "rejected": True},
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", nargs="?", type=Path, default=HERE / "rho_pillar1_quad.json")
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--json", type=Path, help="save the exact verification results")
    args = parser.parse_args()
    result = verify(args.density, args.seconds)
    report = json.dumps(result, indent=2) + "\n"
    print(report, end="")
    if args.json:
        args.json.write_text(report, encoding="ascii")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, OSError, subprocess.SubprocessError) as error:
        raise SystemExit(f"Verification failed: {error}") from error
