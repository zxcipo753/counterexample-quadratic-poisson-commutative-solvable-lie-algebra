# Refutation of the Quadratic-Degree Bound for Complete Poisson-Commutative Subalgebras of Solvable Lie Algebras

Qian Peng and Peiwei Wu  
December 30, 2026 · [Release v1.0.0](https://github.com/zxcipo753/counterexample-quadratic-poisson-commutative-solvable-lie-algebra)  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Result

Let $V$ have dimension five over a field of characteristic zero. The free two-step nilpotent Lie algebra
$L=V\oplus\Lambda^2 V$ has bracket $[u,v]=u\wedge v$ on $V$ and central second summand. Its dimension is 15 and its index is 11. A complete Poisson-commutative subalgebra of $S(L)$ must therefore have transcendence degree 13.

| Maximum total degree of the generators | Largest possible transcendence degree |
| ---: | ---: |
| 1 | 11 |
| 2 | 12 |
| 3 | 13 |

Every linear coordinate has degree one, including the ten central coordinates. The bound of 12 applies to any choice of quadratic or lower-degree generators, including inhomogeneous and redundant sets. Products have unrestricted degree.

The explicit quadratic bound attributed to Milovanov appears in [Ooms (2011), §2.9, Conjecture 30](https://arxiv.org/html/1110.0363#p13.15.3) and [Ooms (2018), §1.1](https://arxiv.org/html/1802.07951v1#p3.1). [Korotkevich (2009), p. 1755, Conjecture 2](https://doi.org/10.1070/SM2009v200n12ABEH004057) gives the linear and quadratic family formulation.

## A complete family

Write $(x,Z)\in V^*\oplus\Lambda^2 V^*$ with coordinates $x_i,z_{ij}$ in an ordered basis. Start with all ten $z_{ij}$ for $i<j$ and adjoin, in order,

$$
x_1,\qquad z_{13}x_2-z_{12}x_3,\qquad \sum_{i=1}^5 x_i R_i(Z).
$$

For the four indices $a<b<c<d$ other than $i$, the signed Pfaffian is

$$
R_i(Z)=(-1)^{i-1}(z_{ab}z_{cd}-z_{ac}z_{bd}+z_{ad}z_{bc}).
$$

The vector $R(Z)$ lies in the radical of $Z$. All 13 functions commute, and the Jacobian minor on the ten central columns followed by $x_1,x_3,x_5$ is $-z_{12}R_5(Z)$. It equals $-1$ when $z_{12}=z_{34}=1$ and the other central coordinates vanish. The first 11, 12 and 13 functions attain the three maxima.

## Reading the proof

[The manuscript](main.tex) is self-contained. Section 1 reduces a putative complete quadratic family to three linear maps of $Z$ whose values are generically independent and pairwise isotropic. Sections 2 and 3 use their exterior product to obtain a cubic two-form and a rank condition on every four-dimensional quotient.

Section 4a reconstructs an alternating tensor on five coordinate charts by Euler contraction. Section 4b gives an independent proof by differentiating along pencils through rank-two forms. Section 4c checks the 45-dimensional space by exact coefficient elimination. Sections 5 and 6 force a fixed line into the span of the three vectors, then show that their projections along this line span at most one dimension.

## Reproducing the checks

Run [verify.py](verify.py) from the repository directory with Python 3.9 or later. It uses only the standard library and reads no data files.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

A successful run ends with `PASS`, exits with status 0 and writes nothing to standard error. Keep assertions enabled.

| Check | Expected result |
| --- | --- |
| Family | 78 zero polynomial brackets and Jacobian ranks 11, 12, 13 |
| Cubic equations over the rationals | 2,200 coefficients, 1,750 restriction pivots, 405 further wedge pivots, nullity 45 |
| Independent scalar calculation | 220 scalar cubics reduce to 45, then 450 columns reduce to 45 |
| Tensor reconstruction | Five charts and ten overlaps agree for both parameterizations |
| Euler contraction | All 150 monomial bivectors give the factor 5 |
| Failure of the linear conditions to imply decomposability | A trace-free example has exterior-square coefficient 2 |

The program also tests polynomial identities for the fixed line and the final projection. Supplementary checks include proposed triples, 133 commuting pair cases in the full 70-parameter gradient space, and a linear calculation on the exterior cube of the space of linear maps. These finite tests illustrate the obstruction. The manuscript proves the universal upper bound.

## Citation and integrity

[CITATION.cff](CITATION.cff) gives the preferred article citation. [.zenodo.json](.zenodo.json) describes the preprint. The paper and verifier are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[SHA256SUMS.txt](SHA256SUMS.txt) lists the other five release files. To check them on macOS, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```
