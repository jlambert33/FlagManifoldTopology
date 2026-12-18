# C++ implementation

> **AI disclaimer.** Everything in this `cpp/` folder (`flag_poincare.cpp`, `compare.py`, `Makefile`
> and this README) was written by **Claude Opus 5.5** (Anthropic) in December 2026, at the request
> of Jordan Lambert. The mathematics it implements is that of the paper below. The SageMath
> implementation in the repository root was written by Jordan Lambert.

A standalone C++ program (no SageMath needed) that computes the Poincaré polynomials of the real flag
manifolds G/P_Θ of split real forms, for every Θ, using the cellular homology of the Bruhat
decomposition as in

> J. Lambert, L. Rabelo, *Integral Homology and Poincaré Polynomials of classical and exceptional
> Real Flag Manifolds*, [arXiv:2605.04944](https://arxiv.org/abs/2605.04944).

## Build and run

    make                                   # needs g++ (C++17) with OpenMP; no -march=native by default
    ./flag_poincare E 7                    # all Θ, prime p = 2^31-1
    ./flag_poincare E 7 2147483629         # a second prime, as a cross-check
    ./flag_poincare E 8 2147483647 1,2,64  # selected Θ (bit i-1 <-> node i)
    ./flag_poincare E 6 2147483647 all --both   # also check the signs (see below)
    ./flag_poincare E 7 0 all --z12             # exact ranks over Z[1/2] + certificate of the torsion (see below)
    ONLY_THETA=15 ./flag_poincare E 8 0 15 --z12   # one Θ, building only W^Θ (see below)
    make check                             # compare with ../results/*.txt (needs sympy)

Output: one line per Θ; `[1, 3]  0:1 4:1` means P(t) = 1 + t^4.
`OMP_NUM_THREADS` sets the number of threads (`RANK_THREADS` lowers it in the rank phase only, to save memory); `VERBOSE=1` prints the time per level and
`STATS=1` prints statistics of the elimination.

Ranks up to 10 are supported (keys of 64 bits; B11/C11/D11 would not fit, and their cell counts are out of reach anyway).

Nothing is read from or written to disk: the Weyl group, the covers and the signs are recomputed
in memory at each run, so the `data/` folder is not used.

## What is computed

- **Coefficients** (Theorem 6.1): c(w,w') = (−1)^I · deg(Φ_{w'}^{-1} ∘ Φ_{ŵ_I}) · (1 + (−1)^{ht(γ^∨)}),
  with the InverseShortLex normal form and the degree given by Algorithm 1
  (each insertion NF(su) = u₁⋯u_j r u_{j+1}⋯u_k contributes (−1)^j).
- **Partial flags** (Theorem 6.2): restriction of the boundary to W^Θ.
- **Betti numbers**: rank of each boundary matrix over F_p, by sparse column reduction with
  "clearing". Since rank over F_p ≤ rank over Q, each b_k computed mod p is ≥ the rational b_k;
  agreement for two primes is strong evidence, not a proof.
- **`--z12` (exact, no prime)**: two passes per Θ.
  1. Exact column reduction over ℤ[1/2] of A = ∂/2 (integer entries; a pivot must be a unit ±2^k).
     It gives the ranks over ℚ exactly. If every pivot is a unit, each image has a maximal minor that
     is a unit in ℤ[1/2], so the invariant factors of A are powers of 2: **no odd torsion**.
  2. Ranks of A over F₂. If rank_F₂(A) = rank_ℚ(A) in every degree, the invariant factors of A are
     odd. Together with 1 they are all 1, so those of ∂ = 2A are all 2 and
     **H_i(F_Θ; ℤ) = ℤ^{β_i} ⊕ (ℤ/2)^{T_i}**, with T_i = c_i − β_i − T_{i−1}.
  The log ends with a `RESULT:` line. All Θ of all types up to E7 are certified; for small types the
  invariant factors were also checked against an independent integer Smith normal form (sympy).
  `FP_DUMP=file` writes the boundary of the full flag to a file, for such checks.
- **Torsion**: all coefficients are even, so dim H_k(F; F₂) is the number c_k of k-cells; with the
  2-torsion theorem of the paper, c_k = β_k + T_k + T_{k−1} gives the integral homology from the β_k.

## Implementation

- w ∈ W is stored as μ = w⁻¹ρ in fundamental-weight coordinates, packed in 64 bits.
  Right descents are the negative coordinates; w s_β < w iff ⟨μ, β^∨⟩ < 0; and
  μ(w s_β) = μ − ⟨μ, β^∨⟩ β.
- Elements are generated level by level, each exactly once (w s_i is produced only if i is the
  smallest right descent of w s_i). Keeping the parent and the last letter gives the
  InverseShortLex normal form.
- Lower covers are found by a hash lookup in the previous level.
- `ONLY_THETA=mask` (one Θ ≠ ∅): builds only W^Θ instead of W. W^Θ is not closed under deleting a
  *right* letter, but it is closed under deleting a *left* one (w ∈ W^Θ, s_i w < w ⇒ s_i w ∈ W^Θ), so it
  is generated level by level by left multiplication (μ(s_i w) = μ − w⁻¹α_i, with w⁻¹ kept as a small
  matrix for the current level only). Normal forms are then computed directly from μ. Covers and
  Algorithm 1 signs are exactly those of the full flag restricted to W^Θ (Theorem 6.2). Checked against
  the full computation for all 356 Θ of E6, E7, F4, C5, D6 and A6.
- The elimination produces almost no fill-in (reduced columns ≈ 1.03× the original ones up to E7).

## Sign modes

- default: Algorithm 1 of the paper.
- `--bfs`: a shortcut that does not compute normal forms. It builds a balanced signing of the Bruhat
  graph (in every interval of length 2 the two paths get opposite signs) by breadth-first search over
  the diamonds; such signings are unique up to re-orientation of the cells. It is 25–35 % faster, but
  its equivalence with Algorithm 1 is **not proved**.
- `--both`: computes both and reports (i) diamonds of the Bruhat order in which the signs of
  Algorithm 1, extended to all covers, fail to close, and (ii) covers where the two signings differ
  up to re-orientation. From A2 to E7 (36 million covers for E7) both counts are 0.

## Validation and timings

All 1049 Poincaré polynomials in `../results/` (A2–A6, B2–B7, C3–C7, D4–D7, E6, E7, F4) are
reproduced exactly. Times for all Θ of a type, on a 2-core machine with 7 GB of RAM:

| type | cells | Algorithm 1 | `--bfs` | memory |
|------|------:|------------:|--------:|-------:|
| D7 | 322 560 | 1.2 s | 1.2 s | |
| B7, C7 | 645 120 | 2.3 s | 2.4 s | |
| E7 | 2 903 040 | 19.9 s | 14.5 s | ≈ 260 MB |

## E8

**Done.** All 255 Θ of E8 (the full flag included) were computed in a single run with `--z12` on one
node of the CENAPAD-SP cluster (16 cores): 41 minutes, 28.7 GB of peak memory. Every Θ is certified:
H_i(F_Θ; ℤ) = ℤ^{β_i} ⊕ (ℤ/2)^{T_i}. The full flag gives the rational cohomology of SO(16),
(1+t³)(1+t⁷)(1+t¹¹)(1+t¹⁵)²(1+t¹⁹)(1+t²³)(1+t²⁷), as it should. Results: [`results/E_8.txt`](results/E_8.txt)
and [`results/E_8.csv`](results/E_8.csv).

[`results/`](results/README.md) has the tables for every type computed with this program (3473 Θ, all
certified), with the integer homology of each Θ in the CSV files.

With `ONLY_THETA`, a Θ ≠ ∅ costs |W^Θ| cells: about 7 µs per cell on 2 cores and ≈ 90 bytes per cell.
The 91 Θ with |W^Θ| ≤ 10⁷ took 34 minutes on a 2-core machine (< 1 GB of RAM) and agree with the
full run.

## Not tested

Type G2 (and the m = 6 braid relation) is not covered by the paper's tables and was not tested.
