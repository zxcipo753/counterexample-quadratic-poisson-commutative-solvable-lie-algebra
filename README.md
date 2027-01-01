# Two-step nilpotent counterexamples to Milovanov's conjecture on quadratic Poisson-commutative families

Qian Peng and Peiwei Wu  
December 30, 2026 · [Zenodo archive](https://doi.org/10.5281/zenodo.25791364)

Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

The [paper](main.pdf) shows that on the free two-step nilpotent Lie algebra with $n\ge3$ generators the maximum transcendence degree of a quadratic Poisson-commutative family is $\binom n2+2$. For $n\ge5$ this falls short of completeness. A fourteen-dimensional central quotient gives another counterexample. The paper also gives degree bounds for two brackets and a second proof for five generators using cubic two-forms. [LaTeX source](main.tex)

## Formalization

The [archived Lean 4 development](https://doi.org/10.5281/zenodo.25791364) proves Theorems 1, 2 and 10, all three propositions and all six lemmas. It also proves the bound in Section 3 for families commuting with a fixed $x(v)$, $v\ne0$, and its sharpness in degree three. The statement index in `SCOPE.md` identifies the corresponding Lean declarations. Its line numbers refer to the archived manuscript. In Theorem 10 the formal proof uses mixed variations on the central hyperplane in place of factorization on restricted simple forms. The finite calculations in [verify.py](verify.py) are separate from the Lean proofs.

## The quadratic obstruction

Let $V$ have dimension $n\ge 1$ over a field of characteristic zero. The free two-step nilpotent Lie algebra $L_n=V\oplus\Lambda^2 V$ has bracket $[u,v]=u\wedge v$ on $V$ and central second summand. Put $N=\binom{n}{2}$ and $b=\lceil n/2\rceil$. Completeness means transcendence degree $N+b$. Write $m_d$ for the greatest transcendence degree of a Poisson-commutative subalgebra of $S(L_n)$ admitting generators of total degree at most $d$.

| Generator degree bound | Maximum for $L_n$ | Maximum for $L_5$ |
| --- | --- | ---: |
| $1$ | $N+1$ | 11 |
| $2$ | $N+\min\{2,b\}$ | 12 |
| $b$ | $N+b$ | 13 |

Every coordinate has degree one. The bounds allow inhomogeneous and redundant generating sets. Products have unrestricted degree. A complete quadratic family exists precisely for $n\le 4$. For the single Lie–Poisson bracket, the table gives no general formula for $m_d$ when $3\le d<b$. If the algebra must also commute with a fixed $x(v)$ for $v\ne0$, the exact maximum for cubic generators when $n\ge3$ is $N+\min\{3,b\}$.

The degree question appears in [Korotkevich, Conjecture 2](https://doi.org/10.1070/SM2009v200n12ABEH004057), [Ooms, §2.9, Conjecture 30](https://arxiv.org/abs/1110.0363) and [Ooms, §1.1](https://arxiv.org/abs/1802.07951v1).

## A complete family on the 15-dimensional example

Write $(x,Z)\in V^*\oplus\Lambda^2 V^*$ with coordinates $x_i,z_{ij}$ in an ordered basis. Adjoin to the ten $z_{ij}$ for $i<j$ the following polynomials in order.

$$
x_1,\qquad z_{13}x_2-z_{12}x_3,\qquad \sum_{i=1}^5 x_i R_i(Z).
$$

For the four indices $a<b<c<d$ other than $i$, the signed Pfaffian is

$$
R_i(Z)=(-1)^{i-1}(z_{ab}z_{cd}-z_{ac}z_{bd}+z_{ad}z_{bc}).
$$

The vector $R(Z)$ lies in the radical of $Z$. The Jacobian minor on the ten central columns followed by $x_1,x_3,x_5$ is $-z_{12}R_5(Z)$. It equals $-1$ for $z_{12}=z_{34}=1$ and all other central coordinates zero. The first 11, 12 and 13 functions attain the three maxima.

## A 14-dimensional counterexample

Impose the central relation $e_1\wedge e_2+e_3\wedge e_4=0$ on $L_5$. The quotient has index 10. Its maxima for degrees one, two and three are 10, 11 and 12. Section 7 proves the quadratic obstruction on the hyperplane $z_{12}+z_{34}=0$. The same three noncentral polynomials with nine independent central coordinates give a complete family. The minor is $1$ at $z_{12}=1$, $z_{34}=-1$ and all other entries zero.

## Two brackets

Fix an alternating form $A$ on $V$. The second bracket is constant, given on linear coordinates by $A$ and zero on the central summand. The family may depend on $A$. There is a complete family commuting for both brackets with the $N$ central coordinates and one polynomial of each degree from $1$ to $b$.

For $s=\lfloor\dim(\operatorname{rad} A)/2\rfloor$, any algebraically independent list of polynomials of degrees at most $d$ **in a complete bi-involutive algebra** has length at most

$$
N+\min\{b,\max\{s+1,d\}\}.
$$

This bound is attained for $d\ge s+1$, hence for all positive integer $d$ when $A$ has maximal rank. For $A\ne0$ and $1\le d\le s+1$ the exact maximum length reduces to the single-bracket problem on $2s+1$ generators. It is

$$
N+m_d(L_{2s+1})-\binom{2s+1}{2}.
$$

For $A=0$ the maximum length is $m_d(L_n)$. The least generating degree for completeness with both brackets is $b$ if $n\le6$, if $A$ has rank at least four, or if $n$ is odd and $A$ is nonzero. For even $n$ and rank two it equals the single-bracket minimum on $L_{n-1}$.

Sections 1–3 reduce quadratics to linear maps on alternating forms, use first variations at rank-two forms to bound the span of their values, and give the constructions. Sections 4–5 prove the degree estimates for two brackets. Section 6 identifies the Poisson centralizers for regular frozen arguments at the degree bound. Appendix A classifies the cubic two-forms arising from the linear and exterior-square conditions in dimension five.

## Reproducing the checks

Run [verify.py](verify.py) with Python 3.9 or later and assertions enabled. The program uses only the standard library and reads no data files.

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

A successful run ends with `PASS` and exits with status 0.

| Exact check | Expected result |
| --- | --- |
| Five-generator family | 78 zero polynomial brackets and Jacobian ranks 11, 12, 13 |
| Central quotient | 66 zero polynomial brackets, ranks 10, 11, 12 and the mixed Pfaffian identity |
| Odd pencils | Ten rank cases through size 7, both brackets and independence |
| Even pencils | Ten leading coefficients, skew adjugates and cyclic families through size 8 |
| Cubic equations over the rationals | 2,200 coefficients, ranks 1,750 and 405 in succession, nullity 45 |
| Independent scalar calculation | 220 scalar cubics reduce to 45, then 450 columns reduce to 45 |
| Tensor reconstruction | Five charts and ten overlaps agree for both parameterizations |
| Euler contraction | All 150 monomial bivectors give the factor 5 |
| Failure of the linear conditions to imply decomposability | A trace-free example has exterior-square coefficient 2 |

The program also checks additional identities, proposed triples, commuting pairs in the 70-parameter gradient space and an exterior-power calculation. The manuscript proves the universal bounds and centralizer statements independently of these finite checks.

## Citation and integrity

[CITATION.cff](CITATION.cff) identifies the source version and uses the concept DOI for the article. The expanded results are described in [.zenodo.json](.zenodo.json). The paper and verifier are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[SHA256SUMS.txt](SHA256SUMS.txt) covers the named source files (`main.tex`, `verify.py`, `README.md`, `CITATION.cff`) and the PDF when included in a release. It excludes itself and the repository metadata file `.zenodo.json`. Check the listed files from this directory with

```sh
shasum -a 256 -c SHA256SUMS.txt
```
