# Orbit certificates for fractional triangle decompositions of balanced tripartite graphs

**Xiangpeng Zhu** · Abstract and introduction · Working draft v6  
AI assisted with the derivations, writing and computational checks. This draft has not undergone independent expert review or peer review.

[Full English manuscript (PDF, 19 pages)](Large-Orbits-v6.pdf) · [LaTeX source](Large-Orbits-v6.tex) · [Verification output](expected.txt)

## Abstract

We study fractional triangle decompositions of balanced tripartite graphs whose vertices have equal degrees into the two opposite parts, each at least three quarters of the part size. Fix a part-preserving group of automorphisms and one distinguished orbit in each part. We determine the sharp threshold for a linear orbit certificate that assigns zero mass to every triple of undistinguished orbits. The threshold is $1-p_*\approx0.6983041264$, where $1-5p_*+8p_*^2-8p_*^3=0$. At the smaller orbit proportion $2/3$ we obtain sufficient conditions under additional hypotheses. A regular example on 384 vertices per part rules out an entire two-parameter formula even when its coefficients may depend on the graph. For a family with arbitrarily many disjoint missing diagonal blocks, we give a different formula and determine its exact interval of uniform coefficients, $[9/8,27/7]$. The five starting criteria extend in two directions. The sharp interval persists for every common diagonal density in $[0,1]$, and a smaller sufficient interval survives when orbit sizes vary among the parts. We obtain three sharp formula bounds (the multiplier $3/8$, the density cutoff $1/14$, and the two-sided interval), as well as obstructions to zero mass, graph-independent parameters and graph-dependent parameters in the specified two-term rule. All sharpness and impossibility assertions concern orbit certificates with stated constraints. None gives a counterexample to fractional decomposability. The proofs include finite rational polynomial certificates. The unrestricted $2/3$ question remains open in this work.

## 1. Introduction

A fractional triangle decomposition assigns nonnegative weights to triangles so that the triangles containing any given edge have total weight one. Consider a tripartite graph $G$ with parts $V_1,V_2,V_3$ of size $n$. For each vertex $v$, suppose its degrees into the two other parts coincide and their common value $d(v)$ is at least $3n/4$. A part-preserving automorphism group partitions each $V_i$ into orbits. We distinguish one orbit $C_i$ in each part, call the remaining orbits small, and write
$$
q_i=|C_i|/n,\qquad q=\min_i q_i,\qquad p_i=1-q_i.
$$
Our aim is to understand whether $q\ge2/3$ suffices for a fractional triangle decomposition under these assumptions. The choice of group and distinguished orbits is part of the input throughout.

### 1.1 The certificate and its threshold

Independently sample one orbit in each part with probability proportional to its size. Write $r_i$ for the edge density between the two sampled orbits opposite part $i$, and let $\mathbb E_i$ average over the $i$th coordinate alone. We use the sufficient criterion of [Weighted Orbit Certificates, Theorem 2](https://github.com/Mgmiu/weighted-orbit-certificates/blob/389b65dba2066f8fb8ff31b7eac2b4d0e4485edc/weighted-orbits.tex). For each orbit triple, seek nonnegative numbers $\lambda,L_1,L_2,L_3$ satisfying
$$
\mathbb E_i\lambda=r_i,\qquad \mathbb E_iL_i\le1,\qquad
L_i\le L_j+L_k,\qquad
\lambda\le\sum_i L_i(r_i-1/2).
$$
The mass $\lambda$ belongs to an orbit triple. It need not be the weight of any particular triangle.

Let $\theta_{\rm zero}$ denote the infimum of proportions guaranteeing such a certificate with the extra requirement $\lambda=0$ whenever all three orbits are small. Define $\theta_{\rm cert}$ by dropping this requirement, and $\theta^*$ by asking for the decomposition itself. Then
$$
\theta^*\le\theta_{\rm cert}\le\theta_{\rm zero}.
$$

**Theorem Z.** Let $p_*$ be the real root of $1-5p+8p^2-8p^3=0$. Then $\theta_{\rm zero}=1-p_*$. A family with two orbits per part gives a matching obstruction. In the proof, the same cubic governs both the upper triangle inequality for the constructed coefficients and the elimination of the variables in the obstruction. The lower bound concerns the prescribed partition and the zero-mass constraint.

### 1.2 Sufficient conditions at and above two thirds

In the regular case let $d(v)=\rho n$ for all $v$, put $r_i^*=3r_i/(4\rho)$ and write $H=\sum_i(r_i^*-1/2)$. A line fixes two small orbits and samples the third orbit conditionally among the small orbits in the remaining part $k$. We use $s_+=\max(s,0)$.

| Result | Lower bound on $q$ | Additional hypotheses |
|---|---:|---|
| [Z](Proof.zh.md) | $1-p_*$ | None |
| [P](Positive.zh.md) | $2/3$ | Regular, every small pair has $r_i^*\ge1/8$, and $H\ge0$ on every small triple |
| [P′](Relaxed.zh.md) | $2/3$ | Regular, with $\Pr(H<0)\le1/32$ and $(3/8)p_k\mathbb E_k^A H_+\le r_k^*$ on each line |
| [X](Frontier.zh.md) | $2/3$ | Each small orbit has actual density at least $3/4$ to each distinguished orbit in another part |
| [M](Blocks.zh.md) | $2/3$ | Degree $3n/4$, equal orbit profiles across parts, all small pairs complete except for disjoint empty diagonal blocks |
| [$M_\theta$](Theta.zh.md) | $2/3$ | As in M, with common density $\theta\in[0,1]$ in the designated diagonal blocks |
| [U](Theta.zh.md) | $2/3$ | Degree $3n/4$, the same density pattern, unequal profiles allowed, each special block at most half of the small mass of its part |

The implications can be summarized as follows.

```text
Z or X  →  zero-mass certificate  →  general certificate  →  fractional decomposition
P       →  P′                    →  general certificate
M       →  matched profiles Mθ   →  general certificate
U                                →  general certificate
```

The inclusion of P in P′ is strict. Z, X and P′ are pairwise incomparable as classes of inputs. The examples proving sharpness for Z have small-to-distinguished density $(3-w)/4<3/4$ for positive $w$, so they do not contradict X. The additional family M includes an instance outside all four earlier classes.

### 1.3 Why the weight formula matters

Three constants have different roles. For P the fixed linear rule $\lambda=\alpha H$ needs $\alpha\ge3/8$. Indeed, in the eight-cell example with $q=2/3$, $H=3/2$ and the small triple must carry at least $9/16$. In P′ the rule $\lambda=(3/8)H_+$ can meet every line budget if all small-pair densities are at least $1/14$. An eighteen-cell example reduces the critical budget to $(r+1/2)/8\le r$, proving sharpness for this particular rule. The bound $1/32$ on the conditional frequency of exceptions is sufficient. Its optimality is unknown here.

The [single-instance obstruction](Obstruction.zh.md) has orbit sizes $16,112,256$ in each part. An empty pair forces every cell on its line to have zero mass. At the same time, writing $\mu$ for the mass of $BBB$ and $\nu$ for the average over the three permutations of $SBB$, every certificate satisfies $7\mu+\nu\ge204/553$. The two requirements rule out the formula $aH_++b\min_i h_i$ for every pair of real parameters, where $h_i=r_i-1/2$. An explicit feasible certificate on the same graph establishes that the obstruction concerns the formula.

**Theorem M.** Suppose each part has the same distinguished proportion $q\ge2/3$ and the same small labels of matching sizes. Between different parts, the pairs $S_iS_i$ are empty and all other small pairs are complete. One further small label $B$ may be present with $BB$ complete. Suppose $d(v)=3n/4$ for every vertex. The rule
$$
\lambda=c\left(\min_i h_i\right)_+
$$
on small triples extends to a certificate for every graph in this family if and only if $9/8\le c\le27/7$. Necessity follows from the eight-cell example. For sufficiency, the sizes of all missing blocks enter a local estimate through three variables. A convexity argument reduces the remaining constraints to polynomial inequalities on four triangles times an interval. The [exact calculation](blocks.py) checks 3,216 homogeneous monomial coefficients.

The same interval is necessary and sufficient simultaneously for the eight-cell example, the eighteen-cell example and the 384-vertex-per-part example. Adding $\alpha H_+$ to this last formula would force $\alpha=0$ on the third example, since the cell $SSB$ has densities $0,1,1$ and lies on an empty pair.

**Theorem $M_\theta$ (common diagonal density).** Replace every missing diagonal block in M by a block of common density $\theta\in[0,1]$. For every fixed $\theta$ the exact uniform interval remains $[9/8,27/7]$. The two coefficients attached to a small orbit and the distinguished orbit within the same triple may now differ. The correction cancels in the capacity expression. Its size depends on the difference of the two block masses.

**Theorem U (unequal profiles).** Permit different distinguished proportions $q_i\ge2/3$ and unequal masses for each special label, including zero. Retain the density pattern of $M_\theta$ and the common degree $3n/4$. If each special orbit occupies at most half of the total small mass in its own part, then $3/2\le c\le27/7$ is sufficient. The upper endpoint is sharp. The lower endpoint is not claimed to be sharp. The proof reduces the overlap of two unequal profiles to a weighted average and verifies the resulting inequalities over a six-dimensional cube. See the [proof](Theta.zh.md) and the [exact coefficient check](unequal_bounds.py).

### 1.4 Scope of the computer-assisted proofs

The reductions, the eight-cell necessity argument and the single-graph obstruction are given as mathematical arguments. X has a direct proof. For Z, P, P′, M and the two extensions, the supplied exact polynomial calculations form part of the proofs. Chapter 7 uses 8,344 coefficient positions for the matched case and 869,878 for unequal profiles. The separate sample tests check implementations and cannot establish universal inequalities. The [verification guide](Checks.zh.md) lists the scripts. Run `python -B verify.py` in this directory with assertions enabled.

In U the half-mass assumption bounds the two relative special-block masses in Section 5 of [Chapter 7](Theta.zh.md) by $x\le w/2$ and $y\le W/2$. These are exactly the ranges used for the six-variable Bernstein certificate. The lower bound $R\ge1/16$ does not need them. We do not claim that the half-mass condition is necessary.

### 1.5 Target and remaining cases

**Target (unproved).** Given any graph, group and distinguished orbits as in Section 1, does $q\ge2/3$ always guarantee a feasible solution to the certificate system in Section 1.1?

Z removes $1-q\le p_*$. X removes all cases in which every small-to-distinguished density is at least $3/4$. Among regular inputs, P′ removes those satisfying both line conditions, including all of P. $M_\theta$ and U remove additional structured cases. The remaining search therefore lies in $p_*<1-q\le1/3$, with at least one deficient small-to-distinguished pair, failed regularity or a failed P′ condition, and neither of the two new sufficient hypotheses.

The 27-cell example with orbit sizes $16,112,256$ illustrates why this distinction matters. The old two-parameter rule fails on that graph, yet M$_0$ supplies a certificate. A different test for U has a missing label in one part. At $c=9/8$ one triangle inequality in our construction fails by $3/80$. This calculation only excludes that particular assignment of coefficients. It leaves the general certificate question and the unrestricted three-quarters degree problem unresolved.

[Proof chapters and verification guide](README.md) · [Run log](expected.txt)

## Reproducing the results and building the paper

Run `python -B verify.py` from the extracted v6 directory using Python 3.9 or later. Keep assertions enabled. Compare the output with [expected.txt](expected.txt). The checks cover the specified calculations. They do not verify the entire mathematical argument.

To typeset the manuscript, copy `Large-Orbits-v6.tex` into a separate directory and run the following command twice there to resolve cross-references. This keeps the distributed PDF and its checksum intact.

```sh
pdflatex -interaction=nonstopmode -halt-on-error Large-Orbits-v6.tex
```
