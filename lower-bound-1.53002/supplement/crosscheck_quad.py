"""Cross-check exact point enclosures with independent angular quadrature."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from verify_pillar1_quad import HERE, K_SCALE, compile_enclosure, evaluate, read_density, require


def quadrature(binary, denom, rho, q, points, angles):
    data = [str(angles), str(denom), *(str(n) for row in rho for n in row),
            str(len(points)), *(repr(k/q) for p in points for k in p)]
    run = subprocess.run([str(binary)], input=" ".join(data), text=True,
                         capture_output=True, check=True, timeout=90)
    return list(map(float, run.stdout.split()))


def crosscheck(path):
    start = monotonic()
    side, denom, rho = read_density(path)
    q, seed = side*2**22, 80020
    rng = random.Random(seed)
    random_points = [(rng.randrange(q+1), rng.randrange(q+1)) for _ in range(500)]
    grid = [(i*q//(4*side), j*q//(4*side)) for i in range(4*side+1)
            for j in range(i, 4*side+1)]
    with TemporaryDirectory(prefix="stage80q_check_") as tmp:
        exact, floating = Path(tmp)/"exact", Path(tmp)/"floating"
        compile_enclosure(side, exact)
        subprocess.run(["cc", "-std=c11", "-O3", "-fopenmp", "-Wall", "-Wextra",
                        "-Werror", f"-DN={side}", str(HERE/"pillar1_quad_crosscheck.c"),
                        "-o", str(floating), "-lm"], check=True)
        sampled = quadrature(floating, denom, rho, q, grid, 1440)
        require(len(sampled) == len(grid), "Incomplete grid quadrature")
        highest = sorted(range(len(grid)), key=lambda i: -sampled[i])[:32]
        points = random_points + [grid[i] for i in highest]
        points += [(q,q), (0,0), (0,q), (q,0)]
        values = quadrature(floating, denom, rho, q, points, 65536)
        bounds = evaluate(exact, denom, rho, points, timeout=90)
    margins = []
    for point, value, (lo, hi) in zip(points, values, bounds, strict=True):
        require(lo/K_SCALE <= value <= hi/K_SCALE,
                f"Point {point}/{q}: {value} outside [{lo}, {hi}]/{K_SCALE}")
        margins.append(min(value-lo/K_SCALE, hi/K_SCALE-value))
    worst_grid = max(range(500, 532), key=lambda i: values[i])
    return {
        "passed": True, "seed": seed, "random_points": 500,
        "quarter_grid_points_screened": len(grid), "worst_grid_points_checked": 32,
        "corners_checked": 4, "screening_angles": 1440, "check_angles": 65536,
        "min_distance_to_interval_endpoint": min(margins),
        "worst_grid_point": [str(Fraction(k,q)) for k in points[worst_grid]],
        "worst_grid_float_K": values[worst_grid],
        "worst_grid_K_interval": [str(Fraction(t,K_SCALE)) for t in bounds[worst_grid]],
        "wall_seconds": round(monotonic()-start, 3),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", nargs="?", type=Path, default=HERE/"rho_pillar1_quad.json")
    args = parser.parse_args()
    print(json.dumps(crosscheck(args.density), indent=2))
