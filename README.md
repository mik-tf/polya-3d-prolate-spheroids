# Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25026359.svg)](https://doi.org/10.5281/zenodo.25026359)

A proof that every three-dimensional prolate spheroid, of every eccentricity $e \in [0, 1)$, satisfies Pólya's inequality for Dirichlet eigenvalues. The proof combines separation of variables in prolate spheroidal coordinates, certified Langer-Airy phase bounds, a seven-regime cover closed by directed-rounding interval arithmetic, and a standalone Lean 4 assembly of the case split.

Concept DOI: https://doi.org/10.5281/zenodo.25026359

## Main Result

**Main theorem.** For $\rho \in (0, 1]$ let $E_\rho$ be the prolate spheroid with axis ratio $\rho$ and the volume of the unit ball. For every $\rho \in (0, 1]$ and every $\lambda \ge 0$,

$$N_D(\lambda; E_\rho) \le \frac{2}{9\pi}\,\lambda^{3/2}.$$

Since Pólya's inequality is invariant under similarity, every prolate spheroid in $\mathbb{R}^3$ satisfies it. The case $\rho = 1$ is the ball (Filonov, Levitin, Polterovich and Sher).

- **Theorem A (radial rows):** every radial row is bounded by its classical action divided by $\pi$, plus $\frac14$, plus an explicit small error.
- **Theorem B (angular eigenvalues):** every angular eigenvalue lies above its semiclassical value up to an explicit allowance.
- **Seven-regime cover:** three high-frequency regimes (HF1, HF2, HF3), Faber-Krahn at low energy, a transfer from the ball for $\rho \ge 0.98$, a needle stack of thin slabs for $\rho \le 1/50$, and a compact grid of 273269 boxes with certified Sturm counts.

## Repository Contents

- `paper.md` / `polya-3d-prolate-spheroids.pdf`: full research manuscript.
- `intro/intro.md` / `intro/can-a-drum-outrun-its-volume.pdf`: plain-language companion introduction.
- `figures/`, `intro/figures/`: figures of the paper and the introduction.
- `code/`: interval certifiers (Python `mpmath.iv` and C with directed rounding) and proof scripts for each regime and lemma.
- `code/verify_all_seams_3d.py`: cover check; pins and verifies the SHA-256 hashes of all certified code and result files, reruns the proof scripts and builds the Lean development.
- `code/make_figures.py`: reproducible figure generator (`figures/`, `intro/figures/`).
- `results/`: certificate JSON files and the seam audit.
- `lean/`: standalone zero-Mathlib Lean 4 (`v4.36.0`) development (`Polya3D`, 15 theorems with `#print axioms`, axioms only `propext`, `Quot.sound`, `Classical.choice`, 0 `sorry`).

## Verification

Requires Python 3 with `mpmath`, a C compiler, and Lean 4 `v4.36.0` (via `elan`).

```bash
python3 code/verify_all_seams_3d.py --strict
cd lean && lake build
```

## License

- Research manuscripts and figures: CC BY 4.0 (`LICENSE-paper.md`).
- Verification scripts and Lean 4 code: MIT (`LICENSE`).
