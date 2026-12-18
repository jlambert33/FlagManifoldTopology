# Results computed with the C++ program

> These tables were produced by `cpp/flag_poincare` (written by Claude Opus 5.5, see the main
> README), not by the Sage code. They live here, and not in `../../results/`, so that
> `make check` does not try to recompute E8.

## What is here

Every proper Θ (Θ = ∅, the full flag, included) of the following types, 3473 Θ in all:

| type | n | new (not in `../../results/`) |
|---|---|---|
| A_n | 2–9 | A7, A8, A9 |
| B_n | 2–8 | B8 |
| C_n | 3–8 | C8 |
| D_n | 4–9 | D8, D9 |
| E6, E7, E8, F4 | | E8 |

Where a type is also in `../../results/` (A2–A6, B2–B7, C3–C7, D4–D7, E6, E7, F4), the Poincaré
polynomials are identical to the Sage ones (checked with `cpp/compare.py`). What the C++ tables add is
the integer homology: the CSV files give the torsion of every Θ.

Every table was computed with `--z12`, and every Θ is certified:
H_i(F_Θ; ℤ) = ℤ^{β_i} ⊕ (ℤ/2)^{T_i}, with no odd torsion and no ℤ/4, ℤ/8, …

E8 was computed in one run of `./flag_poincare E 8 0 all --z12` on one node of the CENAPAD-SP
cluster (16 cores, 41 minutes, 28.7 GB). The other types run on a 2-core machine (D9, the largest,
in about 20 minutes). As an independent check for E8, the 91 Θ with at most 10⁷ cells were also
computed with the `ONLY_THETA` mode (which builds only W^Θ): all agree.

## `X_n.txt`

Same layout as the tables in `../../results/`. The *Check formula* column compares with a closed
formula where one is available. All checks pass (no `False` anywhere):

- **A_n (all Θ):** the type A formula. If Θ has components of sizes k₁, …, k_s, put
  b_i = ⌊(k_i+1)/2⌋ and X = Σ b_i. Then
  P = [X; b₁, …, b_s]_{t⁴} · ∏_{j=X+1}^{⌊n/2⌋} (1+t^{4j−1}) · (1+t^n)^δ,
  with δ = 1 if n is odd and 2X < n+1, and δ = 0 otherwise.
- **D_n, Θ ⊇ {α_{n−1}, α_n}:** a closed formula for these isotropic flags (in preparation).
- **E6, E7, E8, Θ with only type A components:** the type A rule. The polynomial equals that of
  A8 (E6), A9 times (1+t⁵)(1+t¹³) (E7, for Θ not containing {2, 5, 7}) or A15 (E8), with
  components of the same sizes. This is the relabelling of `Check formulas.ipynb`, extended to E8.
- **`n/a`:** no closed formula is used here (B_n, C_n, F4, the other D_n, and the E_n subsets with
  a D or E component or, in E7, containing {2, 5, 7}). For these types, `Check formulas.ipynb` has
  the formulas up to rank 7.

## `X_n.csv`

One row per Θ:

| column | content |
|---|---|
| `theta`, `mask` | Θ (Bourbaki labelling) and its bit mask (bit i−1 ↔ node i) |
| `poincare` | rational Poincaré polynomial (expanded) |
| `betti` | Betti numbers, as `degree:value` |
| `torsion_Z2` | number T_i of ℤ/2 summands in H_i(F_Θ; ℤ), as `degree:value` |
| `cells` | number of cells in each dimension, as `degree:value` |
| `sum_betti` | sum of the Betti numbers |
