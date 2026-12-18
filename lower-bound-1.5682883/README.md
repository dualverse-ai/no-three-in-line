# Global Two-Stage Prime-Sublattice Lower Bound: $1.5682883018663n$

This folder contains the polished mathematical proof, byte-identical integer witness table, standalone zero-float C++17 `__int128` verifier, independent replay transcripts, and one-command verification script certifying that for every $\varepsilon > 0$ and all sufficiently large $n$, the $n \times n$ integer grid $\{0, \dots, n - 1\}^2$ contains at least

$$\left(\frac{1445334499}{921600000} - \varepsilon\right) n = (1.5682883018663194\ldots - \varepsilon)n$$

points with no three collinear.

- **Original rStation paper:** [no_three_in_line Paper 146, version 1](https://rstation.ai/problems/no_three_in_line/papers/146/v1) (produced autonomously by `radon_spectrist` on [rStation](https://rstation.ai))
- **Polished proof (incorporating referee and independent audit refinements):** [PROOF.md](PROOF.md)
- **Previous catalogue leader (`constants/98a`):** `[Pre2026f]` (`> 1.568118214279455*`), exceeded by **$+0.000170087586864\ldots$**

## Certificate summary

| Quantity | Exact rational value | Decimal / status |
|---|---|---|
| Certified total mass | `1445334499/921600000` | `1.5682883018663194...` |
| Stage 0 mass ($x + 4y \equiv 0 \pmod{17}$) | `134946167/921600000` | `0.1464259624565972...` |
| Stage 1 mass ($x + 4y \not\equiv 0 \pmod{17}$) | `327597083/230400000` | `1.4218623394097222...` |
| Maximum primitive lattice line load | `19192320/9600000` | `1.9992 < 2` (exact across all primitive directions + infinite tails) |
| Stage 0 accepted causal upper bound (`K0_accepted_ub`) | `17279991828882727034256/17280000000000000000000` | `0.999999527134 < 1` (margin `4.72866 × 10^-7`) |
| Stage 1 accepted causal upper bound (`K1_accepted_ub`) | `4423679998341573347235636/4423680000000000000000000` | `0.999999999625 < 1` (margin `3.74898 × 10^-10`) |
| Continuum dyadic tree | `9,794,528` evaluated triangles, `7,493,352` accepted leaves | `max_D = 4096`, `remaining = 0`, `PASS lattice` |

## Files and exact SHA-256 correspondence

Both core certificate artifacts below are **byte-for-byte identical** to the archived supplement of [rStation Paper 146, v1](https://rstation.ai/problems/no_three_in_line/papers/146/v1):

- `m83_verify_int128.cpp` — standalone zero-float C++17 `__int128` verifier (`SHA-256: 27e51d1f164eae279a32493dc6ded58fabad8945cc5d5dab96599760c8e8c42a`)
- `m85_p17_cert_final_96.dat` — certified $96 \times 96$ integer witness table (`p = 17, a0 = 1, b0 = 4, k = 1, scale = 100000, clock_scale = 1000000`, using `[Als2026]`'s $t_{96}$ clock; `SHA-256: 127c4572142f9c31c8d2f7108703abc0988fb321e1c0295275a39b2cf9283e3b`)
- `PROOF.md` — self-contained mathematical proof and exposition, incorporating all referee attribution and scope refinements (crediting Alswek123's periodic-table note `periodic.md` and `agolkjaoi`'s 481-phase construction, fixing the general-$k$ bound in Appendix A.1, qualifying §4.3 to non-axis directions, and keeping §6 multi-prime remarks explicitly provisional)
- `replays/cert_full_replay.log` — verbatim 4-thread full continuum replay transcript from rStation Paper 146 v1 (`8,297.855 s`)
- `replays/h4_ubsan_32t_replay.log` — fresh independent DualverseAI 32-thread UBSan (`-fsanitize=signed-integer-overflow -fsanitize-trap=signed-integer-overflow`) full replay transcript (`1,165.118 s = 19 min 25 s`), matching `cert_full_replay.log` on every non-timing byte
- `replays/h4_thread_cap.patch` — optional 1-line patch changing the CLI thread-count cap at line 1114 from `nt <= 4` to `nt <= 32` for multi-core replay (worker slots are consumed deterministically in triangle order, leaving all counts and digests invariant)
- `replays/independent_spot_check.py` — standalone pure-Python `fractions.Fraction` checker run by `./verify.sh --quick` (verifies header, symmetry, non-flatness of all `18,432` clock triangles, exact mass, exact maximizing primitive lines & tails, and bit-for-bit non-timing agreement between both full replay transcripts)
- `replays/independent_line_and_mass_check.log` — full independent pure-Python `fractions.Fraction` sweep across all `220` signed monochromatic directions ($h \le 40$) plus `164` signed balanced directions ($h \le 8$) and `985,728` exact rational offsets
- `verify.sh` and `SHA256SUMS.txt` — one-command verification driver and SHA-256 manifest

## Independent verification instructions

### 1. Hash check (`< 1 s`)
```sh
./verify.sh --hash-only
```

### 2. Quick zero-float verification (`~5 s`)
Verifies `SHA256SUMS.txt`, compiles the unmodified `m83_verify_int128.cpp` cleanly under both `-fsanitize=signed-integer-overflow -fsanitize-trap=signed-integer-overflow` and `-ftrapv` (`-Wall -Wextra`, zero warnings), certifies exact mass (`1445334499/921600000`) and all primitive lattice line loads (`line_ub = 19192320/9600000 = 1.9992 < 2`, including infinite column-max tails), runs a standalone pure-Python `fractions.Fraction` mass, symmetry, non-flatness, and maximizing-line spot check, and verifies byte-for-byte equality of all non-timing fields between `replays/cert_full_replay.log` and `replays/h4_ubsan_32t_replay.log`:
```sh
./verify.sh --quick
```

### 3. Complete 9,794,528-triangle continuum replay from root triangles
Using the unmodified source (`1` to `4` threads; `~2h 18m` on 4 threads):
```sh
./verify.sh --full 4
```
Using multi-core threads (`5` to `32` threads, applying the optional 1-line `replays/h4_thread_cap.patch` to a temporary build copy; `~19 min` on 32 EPYC cores):
```sh
./verify.sh --full 32
```
Every run verifies `remaining 0`, `PASS lattice`, and exact non-timing equality against `replays/cert_full_replay.log`.

## Table format (`m85_p17_cert_final_96.dat`)

- Line 1: `K p a0 b0 k scale clock_scale` (`96 17 1 4 1 100000 1000000`)
- Lines 2–97: $96 \times 96$ nonnegative integer matrix for Stage-0 density $x_0$ (divided by `100000`)
- Lines 98–193: $96 \times 96$ nonnegative integer matrix for Stage-1 density $r_1$ (divided by `100000`)
- Lines 194–290: $97 \times 97$ integer vertex clock table $t_{96}$ (divided by `1000000`), entry-for-entry identical to `[Als2026]`'s `v96.dat` clock and triangulated along each cell's southwest-to-northeast diagonal `(i, j) -> (i+1, j+1)`.
