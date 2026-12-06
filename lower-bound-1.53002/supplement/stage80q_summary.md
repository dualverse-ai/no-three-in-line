# Stage 80Q quadratic-wavefront certificate

The symmetric 20 by 20 density in [rho_pillar1_quad.json](rho_pillar1_quad.json)
passes all three gates for the clock $t(x,y)=-(1-x)^2-(1-y)^2$. The numerators
have common denominator 100000.

| Quantity | Exact value | Decimal or count |
| --- | --- | --- |
| Mass \(c_0\) | 6120099/4000000 | 1.530024750 |
| Maximum primitive load | 3966091/2000000 | 1.983045500 |
| Global upper bound on the causal kernel | 997999933/1000000000 | 0.997999933 |
| Line-load slack \(\xi\) | 33909/2000000 | 0.016954500 |
| Kernel slack \(\eta\), lower bound | 2000067/1000000000 | 0.002000067 |
| Boxes tested | | 211594 |
| Accepted leaves | | 158613 |
| Maximum depth | | 14 |

The line verifier sweeps primitive heights 1 through 6 exactly. The density
cap gives the bound 669569/700000 for every larger height. The kernel verifier
uses outward-rounded integer slope intervals in both charts, with a
Machin-series enclosure of \(3/\pi^2\). The clock and density are invariant
under transpose, which exchanges the two charts. The retained closed dyadic
boxes cover \(x\ge y\), including the diagonal. Transposition gives the bound
for \(x\le y\).

| Negative control | Witness | Exact kernel lower bound |
| --- | --- | --- |
| Uniform density 1.30 | \((1,1)\) | \(205479353/200000000>1\) |
| Delivered density scaled to mass 1.56 | \((7/20,1)\) | \(21397737532288/20808673205445>1\) |

Independent arclength quadrature used 65536 angular midpoints per point.
All 500 seeded random points, 32 top points from a 3321-point symmetric
quarter-grid screen, and four corners lay inside their exact point intervals.
The largest high-resolution value among the screened points checked was
0.991877186735687 at \((19/80,23/80)\).

The Clarabel cutting-plane run took 105.467 s on CPU. Its best sampled
candidate came from round 13 and had mass 1.535877675. The quarter-grid
missed a narrow diagonal peak. For the delivered profile, first floor each
candidate numerator after multiplication by 9985/10000. Blend 28% of that
profile with 72% of the Stage 61C seed rescaled to mass 1.53005 and rounded
to denominator 100000. Round the blended numerators to integers, multiply
them by 99934/100000, and round to integers again. The 1.533 stretch target
and a 24 by 24 profile were outside the completed certification.

Run from this directory with a C compiler supporting OpenMP and
`__int128`.

```sh
OMP_NUM_THREADS=5 OMP_THREAD_LIMIT=5 python3 -I -S verify_pillar1_quad.py
OMP_NUM_THREADS=5 OMP_THREAD_LIMIT=5 python3 -E -B crosscheck_quad.py
```

Standalone verification took 30.203 s, of which 29.683 s was the global
cover. The independent quadrature cross-check took 6.791 s. Exact values
and the density checksum are in [stage80q_summary.json](stage80q_summary.json).
