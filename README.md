# Unconditional arithmetic quantum unique ergodicity for arbitrary fixed congruence subgroups of Sp4(Z) and fixed irreducible U(2)-types

**Qian Peng and Peiwei Wu** · v1.1.0 · January 1, 2027

This release extends the full-level spherical result to any fixed subgroup
$\Gamma(N)\subset H\subset\mathrm{Sp}_4(\mathbb Z)$, allowing equality,
and any fixed irreducible $\mathrm U(2)$ type. The limit is taken as the
quadratic energy grows. The level, compact type and finite set of excluded
primes stay fixed.

Theorem 1 concerns normalized cuspidal joint eigenvectors, including old
vectors, non-spherical and holomorphic types, and CAP forms satisfying the
same hypotheses. It gives a scalar spatial matrix limit and Haar probability
for the ordered frame trace, including on the Klingen and Siegel walls
($\lambda=c=1$). It assumes no Ramanujan bound and uses no theorem of
Ratner. The result does not address growth of holomorphic weight or level.

## Manuscript

`main.tex` contains the complete article, the appendix on obstructions and
the bibliography. It uses the standard LaTeX article class, Latin Modern,
geometry, AMS packages, microtype and hyperref. The references are inline.
No external figures, data files or bibliography database are needed.

Sections 1–5 derive the tail estimate from the symplectic equations for
$Z$ and $W_2$. Sections 6–9 retain the equations on limiting measures and
exclude rational marks. Sections 10–14 identify the projected probability.
Section 15 returns to the given cover, describes the possible polarization
at a fixed momentum and treats scalar isotypic vectors.

## Run the finite checks

Use Python 3.8 or later in the directory containing `verify.py`.

```sh
python3 -I -B verify.py
```

The verifier uses only the standard library and needs no files or network
access. It prints a line for each completed test group and exits with status
zero on success. A failed check raises an exception.

| Manuscript | Checks |
| --- | --- |
| §§1–4 | Level permutations at ten moduli, parabolic lists at 2, 3 and 5, reciprocal polynomials, central phases and mixed-prime translations |
| §5 | Input and output heights through eight shifts, the positive exponent and the weighted count of preimages |
| §§8–9 | Hecke path counts, symbolic even operators, stable lattices and 104 split or nonsplit tests at positive denominator levels |
| §§12–15 | Shear factorizations, root brackets, all 256 root subsets and 117 compact types |

In §5 the output threshold $Rp^j$ for $B^i$ uses input threshold
$Rp^{j-i}$. The identity
$|c_i/c_j|^2 p^{\sigma(i-j)}=w_{p,i}/w_{p,j}$ uses
$w_{p,i}=|c_i|^2 p^{+\sigma i}$. The verifier checks the cancellation
for both signs of $j-i$.

Some residue and denominator tests are sampled. The computations do not
establish universal lattice counts, the analytic estimates, disintegration,
entropy or convergence. Those arguments are in the manuscript.

## Citation and license

This is an in-place update of [Zenodo concept 25865539](https://doi.org/10.5281/zenodo.25865539).
The [original v1.0.0 preprint](https://doi.org/10.5281/zenodo.25865540)
was published on January 1, 2027. Its DOI identifies that earlier release.
The concept DOI covers all versions. See `CITATION.cff` for the authors
and release metadata and `LICENSE` for the MIT license.
