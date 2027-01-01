# Arithmetic quantum unique ergodicity for spherical Siegel–Maass cusp forms

Qian Peng and Peiwei Wu · Version 1.0.0 · January 1, 2027

The paper treats the full-level quotient
$\mathrm{Sp}_4(\mathbb{Z})\backslash\mathrm{Sp}_4(\mathbb{R})/\mathrm{U}(2)$.
For every sequence of normalized spherical cusp forms jointly diagonalizing
the invariant differential operators and the Hecke algebra, with Laplace
eigenvalues tending to infinity, the mass measures converge to invariant
probability. No mass escapes. The ordered frame limits are Haar even on
the Klingen and Siegel spectral walls, so $\lambda=c=1$.

The theorem includes spherical CAP forms of Saito–Kurokawa type. It imposes
no bound on the Satake parameters. In particular, the argument for a
symplectic splitting uses the divergent sum of prime reciprocals.

## Reading the paper

The complete manuscript and bibliography are in `main.tex`.

| Sections | Argument |
| --- | --- |
| 1–2 | The theorem, Hecke normalizations, and the two gaps that cover the cusp |
| 3–5 | Parabolic recurrences, radical projections, and uniform tail estimates |
| 6–7 | Ordered frame probabilities and Hecke equations under conditioning |
| 8–9 | Flag returns, stable lattices, and the energy in denominator levels |
| 10–11 | Conditional entropy, stabilizer labels, rationality, and shearing |
| 12–14 | Parabolic comparisons, the full diagonal group, and both singular walls |
| Appendix A | Local obstructions and the scope of the argument |

## Reproducing the finite checks

From this directory, run the following command with Python 3.9 or later.

```sh
python3 -I -B -W error verify.py
```

The script uses only the standard library and requires no input files.
It checks finite examples of Hecke cosets and paths, character sums,
recurrences, stable lattices, root brackets, and shears. In Section 5
it tests the positive weight $w_{p,i}=|c_i|^2p^{+\sigma i}$ and the exact
cancellation $p^{\sigma(j-i)}p^{-\sigma(j-i)}=1$ for both signs of $j-i$.
A successful run ends with “Finite checks passed” and exits with status 0.
The computations cover finite identities only. The analytic estimates and
measure arguments are proved in the manuscript.

Citation metadata are in `CITATION.cff`. The MIT license is in `LICENSE`.
