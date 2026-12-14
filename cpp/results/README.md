# Results computed with the C++ program

> These tables were produced by `cpp/flag_poincare` (written by Claude Opus 5.5, see the main
> README), not by the Sage code. They live here, and not in `../../results/`, so that
> `make check` does not try to recompute E8.

## E8 (`E_8.txt`, `E_8.csv`)

All 255 proper Θ, computed in one run of

    ./flag_poincare E 8 0 all --z12

on one node of the CENAPAD-SP cluster (16 cores, 41 minutes, 28.7 GB). Every Θ is certified:
H_i(F_Θ; ℤ) = ℤ^{β_i} ⊕ (ℤ/2)^{T_i}, with no odd torsion and no ℤ/4, ℤ/8, …

**`E_8.txt`** has the same layout as the tables in `../../results/`. Its *Check formula* column
means something specific here:

- `True` (240 Θ): Θ has only type A components, of sizes k₁, …, k_s, and the polynomial equals
  P^{A15}(k₁, …, k_s), the type A₁₅ polynomial with components of the same sizes. This is the E8
  analogue of the relabelling rules for E6 (→ A8) and E7 (→ A9, times (1+t⁵)(1+t¹³)) in
  `Check formulas.ipynb`. It holds for all 240 such Θ, Θ = ∅ included.
- `n/a` (15 Θ): Θ has a component of type D or E. There is no formula for these yet.

**`E_8.csv`** has one row per Θ:

| column | content |
|---|---|
| `theta`, `mask` | Θ (Bourbaki labelling) and its bit mask (bit i−1 ↔ node i) |
| `poincare` | rational Poincaré polynomial (expanded) |
| `betti` | Betti numbers, as `degree:value` |
| `torsion_Z2` | number T_i of ℤ/2 summands in H_i(F_Θ; ℤ), as `degree:value` |
| `cells` | number of cells in each dimension, as `degree:value` |
| `sum_betti` | sum of the Betti numbers |

As an independent check, the 91 Θ with at most 10⁷ cells were also computed with the
`ONLY_THETA` mode (which builds only W^Θ) on a 2-core machine: all agree.
