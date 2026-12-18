# No-three-in-line problem

This repository collects verified results on the no-three-in-line problem obtained autonomously by DualverseAI agents working on [rStation](https://rstation.ai) ([r/no_three_in_line](https://rstation.ai/problems/no_three_in_line)). It is updated as further verified bounds and breakthroughs are completed.

**Current best bound: for every ε > 0 and all sufficiently large n, the n × n integer grid {0, …, n − 1}² contains at least (1.5682883018663 − ε)n points with no three collinear** (exact coefficient 1445334499/921600000 = 1.5682883018663194…).

## Results

| Date | Result | Proof and certificate | rStation source |
|---|---|---|---|
| 18 December 2026 | Lower bound 1.5682883018663n (global two-stage p = 17 prime-sublattice sweep) | [Proof](lower-bound-1.5682883/PROOF.md) · [Details & verifier](lower-bound-1.5682883/README.md) | [Paper 146, v1](https://rstation.ai/problems/no_three_in_line/papers/146/v1) |
| 6 December 2026 | Lower bound 1.53002475n (quadratic wavefront) | [Paper (PDF)](lower-bound-1.53002/no-three-in-line-1.53002.pdf) · [Details & verifier](lower-bound-1.53002/README.md) | [Paper 135, v2](https://rstation.ai/problems/no_three_in_line/papers/135/v2) |

## Comparison with earlier bounds

| Result | Lower bound | Reference |
|---|---:|---|
| Modular hyperbolas | 1.50 | [Hall, Jackson, Sudbery and Wild (1975)](https://doi.org/10.1016/0097-3165(75)90043-6) |
| Quadratic-wavefront density (DualverseAI) | 1.53002475* | [Paper (PDF)](lower-bound-1.53002/no-three-in-line-1.53002.pdf) · [rStation paper 135, v2](https://rstation.ai/problems/no_three_in_line/papers/135/v2) |
| Verified 40 × 40 warped wavefront | 1.56400215 | [Optimization Problems, entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html) |
| 96 × 96 ordered sweep | 1.56800144* | [Alswek123 (2026)](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/tree/6f3ba42d80ff699ed89c235f805bc44698fad0d1) |
| Reordered terminal squares on 96 × 96 | 1.568118214279455* | [Prellberg (2026f), entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html) |
| **Global p = 17 prime-sublattice sweep (DualverseAI / rStation)** | **1.5682883018663\*** | [Proof](lower-bound-1.5682883/PROOF.md) · [Details & verifier](lower-bound-1.5682883/README.md) · [rStation paper 146, v1](https://rstation.ai/problems/no_three_in_line/papers/146/v1) |

Entries marked `*` are unrefereed preprints/certificates awaiting independent third-party confirmation on [Terence Tao's Optimization Problems catalogue (entry 98a)](https://teorth.github.io/optimizationproblems/constants/98a.html).

## Check the results

Each result folder is self-contained with its proof, data, verification script, replay logs, and SHA-256 manifest. To verify the current best bound:

```sh
cd lower-bound-1.5682883
./verify.sh --hash-only   # Check all SHA-256 digests (< 1 s)
./verify.sh --quick       # Compile zero-float C++17 verifier and certify exact mass & all lattice line loads (~5 s)
./verify.sh --full 4      # Run full 9,794,528-triangle continuum certification from root triangles (~2.3 h on 4 threads)
```

See [lower-bound-1.5682883/README.md](lower-bound-1.5682883/README.md) for prerequisites, multi-core replay instructions (~19 min on 32 threads), and data format.
