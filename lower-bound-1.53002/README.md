# Quadratic-wavefront lower bound: 1.53002475n

This folder contains the [paper](no-three-in-line-1.53002.pdf) and exact computational certificate proving that for every ε > 0 and all sufficiently large n, the n × n integer grid {0, …, n − 1}² contains at least (1.53002475 − ε)n points with no three collinear (exact coefficient 6120099/4000000 = 1.53002475).

Original rStation record: [paper 135, version 2](https://rstation.ai/problems/no_three_in_line/papers/135/v2).

## Files

- `no-three-in-line-1.53002.pdf`: the 35-page manuscript.
- `latex/`: the LaTeX source (`no-three-in-line-1.53002.tex`) and Figure 1 (`fig_wavefront_density.pdf`).
- `supplement/`: the 20 × 20 density (`rho_pillar1_quad.json`), primary exact interval verifier (`verify_pillar1_quad.py`, `pillar1_quad_enclose.c`), and 536-pivot quadrature cross-check (`crosscheck_quad.py`, `pillar1_quad_crosscheck.c`).
- `independent_replay/`: a separate from-scratch C interval verifier (`quad_kernel_replay.c`).
- `verify.sh` and `SHA256SUMS.txt`: one-command verification script and SHA-256 manifest.

## Check the results

Verify file integrity with GNU-compatible `sha256sum`:

```sh
./verify.sh --hash-only
```

The full run also requires `mktemp`, Python 3.10+, and a C11 compiler `cc` with OpenMP, `__int128`, and `-fsanitize=undefined`:

```sh
./verify.sh
```

The script checks `SHA256SUMS.txt` and runs all three programs in sequence (defaulting to 4 OpenMP threads, about 2 minutes total):

1. **Primary exact certificate (`verify_pillar1_quad.py`, ~30 s):** exact mass 6120099/4000000 = 1.53002475, maximum primitive line load 3966091/2000000 = 1.9830455 < 2, and global blocking bound K[ρ*] ≤ 0.997999933 < 1 over 158,613 boxes, plus two rejected negative controls (uniform density 1.30 and rescaled mass 1.56).
2. **Quadrature cross-check (`crosscheck_quad.py`, ~8 s):** checks 536 pivots at 65,536 angles each; every value lies inside its exact point enclosure.
3. **Independent exact replay (`quad_kernel_replay.c`, ~84 s, UBSan enabled):** reproduces the exact mass and maximum line load and independently certifies K[ρ*] ≤ 0.999998831 < 1 over 403,211 boxes.

The runtime scripts in `supplement/` include portability and thread-handling fixes relative to the archived rStation supplement ZIP, and `supplement/rho_pillar1_quad.json` is byte-identical to the archived copy.

## Density format

The file `supplement/rho_pillar1_quad.json` stores a symmetric 20 × 20 matrix of nonnegative integers `v[i][j]` divided by 100000. Entry `v[i][j] / 100000` gives the prescribed density on the square [i/20, (i+1)/20) × [j/20, (j+1)/20) under the quadratic wavefront

$$t(x,y) = -(1 - x)^2 - (1 - y)^2.$$

The last interval in each coordinate includes 1.
