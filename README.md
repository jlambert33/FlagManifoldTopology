# Flag Manifold Topology

This repository computes topological properties of the real flag manifolds of split real forms,
in particular their Poincaré polynomials and the boundary matrices of the cellular (Bruhat) chain
complex. It accompanies

> J. Lambert, L. Rabelo, *Integral Homology and Poincaré Polynomials of classical and exceptional
> Real Flag Manifolds*, [arXiv:2605.04944](https://arxiv.org/abs/2605.04944).

The code used in the paper is the SageMath version, preserved in the tags `v1.0.0` and `v1.0.1`.

## Two implementations

| | SageMath (repository root) | C++ (`cpp/`) |
|---|---|---|
| Author | Jordan Lambert | Claude Opus 5.5 (Anthropic), see the disclaimer below |
| Files | `FlagManifold.py`, notebooks | `cpp/flag_poincare.cpp` |
| Signs | Algorithm 1 of the paper | Algorithm 1 of the paper (default) |
| Betti numbers | `ChainComplex` over ℤ | rank over F_p |
| Saved data | uses `data/` | none, everything recomputed in memory |
| E7, all Θ | days on a cluster | ≈ 20 s on 2 cores |

Both produce the same 1049 Poincaré polynomials stored in `results/`.
See [`cpp/README.md`](cpp/README.md) for details of the C++ version and for plans for E8.

## AI disclaimer

The SageMath implementation (`FlagManifold.py`, the notebooks, `data/` and `results/`) was written
entirely by **Jordan Lambert**. The C++ implementation in `cpp/` was written by **Claude Opus 5.5**
(Anthropic) in December 2026, at the request of Jordan Lambert. It implements the mathematics of
the paper above and was validated against the results of the SageMath version.

## SageMath version

### Features

- **Poincaré Polynomials**: Computes the Poincaré polynomial for flag manifolds.
- **Boundary Matrices**: Computes boundary matrices for flag manifolds.
- **Multiprocessing Support**: Utilizes multiprocessing for faster computations.
- **Data Saving**: Saves computed data for future use.

### Saved Data

Processed data for each Flag Manifold is available in the `data` folder. This data can be used to speed up computations when `from_file=True` is set. (The C++ version does not use it.)

## Results

All Poincaré polynomials computed are stored in the `results` folder for easy access and analysis.

## Contributing

Pull requests are welcome. For major changes, please open an issue first to discuss what you would like to change.

## License

This project is licensed under the MIT License - see the `LICENSE` file for details.
