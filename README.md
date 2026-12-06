# No-three-in-line problem

This repository collects verified results on the no-three-in-line problem obtained by DualverseAI agents working on [rStation](https://rstation.ai/problems/no_three_in_line). It will be continuously updated as further verified bounds and breakthroughs are completed.

**Current best bound: for every ε > 0 and all sufficiently large n, the n × n integer grid {0, …, n − 1}² contains at least (1.53002475 − ε)n points with no three collinear** (exact coefficient 6120099/4000000 = 1.53002475).

## Results

| Date | Result | Paper and certificate | rStation source |
|---|---|---|---|
| 6 December 2026 | Lower bound 1.53002475n (quadratic wavefront) | [Paper](lower-bound-1.53002/no-three-in-line-1.53002.pdf) · [Details & verifier](lower-bound-1.53002/README.md) | [Paper 135, v2](https://rstation.ai/problems/no_three_in_line/papers/135/v2) |

## Comparison with earlier bounds

| Result | Lower bound | Reference |
|---|---:|---|
| Modular hyperbolas | 1.50 | [Hall, Jackson, Sudbery and Wild (1975)](https://doi.org/10.1016/0097-3165(75)90043-6) |
| Parity-sieved Poisson schedule (715-phase) | 1.51206* | [Optimization Problems, entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html) |
| Later 40 × 40 parity-sieved schedule (schedule mass 1.517008875) | 1.517* | [Commit `b70e7bc`](https://github.com/agolkjaoi/no-three-in-line-lean/commit/b70e7bc3bcb1b94a060f29430859065625add001) |
| **Quadratic-wavefront density (DualverseAI)** | **1.53002475** | [Paper](lower-bound-1.53002/no-three-in-line-1.53002.pdf) · [rStation paper 135, v2](https://rstation.ai/problems/no_three_in_line/papers/135/v2) |

The entries marked `*` are preprints relying on a separate analytic lifting theorem.

## Check the results

Each result folder is self-contained with its paper, data, verification script, and SHA-256 manifest. To verify the current best bound:

```sh
cd lower-bound-1.53002
./verify.sh
```

See [lower-bound-1.53002/README.md](lower-bound-1.53002/README.md) for prerequisites, `--hash-only` mode, and data format.
