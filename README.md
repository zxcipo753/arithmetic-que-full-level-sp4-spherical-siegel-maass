# Unconditional arithmetic quantum unique ergodicity for arbitrary fixed congruence subgroups of Sp4(Z) and fixed irreducible U(2)-types

**Qian Peng and Peiwei Wu** · v1.1.1 · January 1, 2027

Theorem 1 applies to every fixed subgroup
$\Gamma(N)\subseteq H\subseteq\mathrm{Sp}_4(\mathbb Z)$, including
nonnormal subgroups, and every fixed irreducible $\mathrm U(2)$-type.
The quadratic energy tends to infinity. The level, type and finite set
$\Sigma$ of excluded primes stay fixed, with $\Sigma$ containing all
prime divisors of $2N$. A type occurring in a holomorphic representation
is allowed. There is no assertion that holomorphic lowest-weight vectors
of fixed weight supply such a sequence.

The sections are normalized cuspidal joint eigenvectors of $D_2,D_4$
and of $Z,W_2$ at each prime outside $\Sigma$. Old vectors and CAP and
endoscopic forms satisfying these hypotheses are included. The spatial
matrix limit is $I_V\,dm_H/d_\tau$. After averaging over the stabilizer
of the limiting momentum, the ordered frame trace tends to Haar
probability even on the Klingen and Siegel walls ($\lambda=c=1$).
The ordered matrix itself may retain nonscalar polarization. The proof
assumes no Ramanujan bound and uses no theorem of Ratner.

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

The preprint is archived under [Zenodo concept 25865539](https://doi.org/10.5281/zenodo.25865539)
(first released on January 1, 2027 as [v1.0.0](https://doi.org/10.5281/zenodo.25865540);
expanded in [v1.1.0](https://doi.org/10.5281/zenodo.25866759); polished in v1.1.1 without
changing the theorems). The concept DOI covers all versions. See `CITATION.cff` for the authors
and release metadata. The manuscript is released under CC BY 4.0 and the
verification code under the MIT license (`LICENSE`).

## Author Contributions / AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
