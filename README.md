# Weighted Orbit Certificates for Fractional Triangle Decompositions of Balanced Tripartite Graphs

**Xiangpeng Zhu** · Working paper

[Full English paper · v6 (19 pages)](large-orbits-v6/Large-Orbits-v6.pdf) · [LaTeX source · v6](large-orbits-v6/Large-Orbits-v6.tex) · [Download v6 (ZIP)](large-orbits-v6.zip)

[Original two-orbit paper (PDF)](Weighted-Orbit-Certificates.pdf) · [LaTeX source](weighted-orbits.tex) · [Verification script](verify_orbits.py)

## Large-orbit extension · v6

[English abstract and introduction](large-orbits-v6/Introduction.en.md) · [中文总览与七册证明](large-orbits-v6/README.md) · [Verification guide](large-orbits-v6/Checks.zh.md)

The new working draft studies a fixed orbit partition with one distinguished orbit per part. It gives a sharp threshold for the zero-mass certificate and sufficient conditions at $q \ge 2/3$ for several structured families. The unrestricted case remains unresolved. The extension includes computer-assisted proofs and has not undergone independent expert review or peer review.

Extract the ZIP and run `python -B verify.py` from the extracted directory with Python 3.9 or later. The script uses the standard library and checks the file manifest before running the calculations. The sections below describe the original two-orbit paper.

## Main result of the original paper

Let each of the three parts of a graph have $n$ vertices. Suppose every vertex has exactly $d$ neighbours in each other part, and a single group of automorphisms preserves all three parts and has at most two vertex orbits in each. Then

$$d \geq 3n/4 \quad\Longrightarrow\quad G\text{ admits a fractional triangle decomposition.}$$

In such a decomposition each triangle is given a nonnegative weight and the weights on triangles containing any fixed edge sum to one. The orbit sizes may differ. The paper gives a matching obstruction at $d=\lceil 3n/4\rceil-1$ for every even $n$.

## Reading the argument

- **Section 2** derives the weighted certificate by averaging a dual edge weighting over the group.
- **Sections 3–5** correct a signed array on the eight triples of orbits and prove the coefficient inequalities.
- **Section 6** proves sharpness and gives a 24-vertex example where unit coefficients fail.
- **Sections 7–8** give two sufficient conditions with just one transitive part and show why average density alone cannot suffice.
- **Section 9** describes independent computational checks.

The regularity and symmetry assumptions are essential to the scope of the main theorem. The paper does not establish the unrestricted tripartite threshold or the Daykin–Häggkvist conjecture.

## Reproduce the checks

Run the following with Python 3.9 or later, with assertions enabled. No third-party packages are required.

```sh
python verify_orbits.py
```

The script checks the 24-vertex example, expands the three inequalities in Lemma 3 as polynomials, and verifies the certificate on 6,912 rational parameter tuples. The expected counts are 5,755 uncorrected cases, 714 in Case I, and 443 in Case II. These are tests of the formulas on density arrays, not counts of nonisomorphic graphs. The proof does not depend on the tests.

## Build the paper

```sh
pdflatex -halt-on-error weighted-orbits.tex
pdflatex -halt-on-error weighted-orbits.tex
```

The distributed PDF also embeds the source and script as attachments. To reproduce the packaging with Poppler, run

```sh
pdfattach weighted-orbits.pdf weighted-orbits.tex with-source.pdf
pdfattach with-source.pdf verify_orbits.py Weighted-Orbit-Certificates.pdf
```

## Research status

This is a working draft. The proof has not undergone independent expert review or peer review. AI tools assisted with the mathematical derivations, computational checks and writing. Corrections and related references are welcome through GitHub Issues.

The paper builds on the triangle case of [A Sharp Density Threshold for Maximum Cuts in Cayley Graphs over Odd Cyclic Quotients](https://github.com/Mgmiu/odd-cyclic-quotients-maximum-cuts).
