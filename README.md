# Large Orbits and Fractional Triangle Decompositions of Balanced Tripartite Graphs

**Xiangpeng Zhu** · Working paper · v6

**[Read the paper (PDF, 19 pages)](Large-Orbits-v6.pdf)** · [LaTeX source](Large-Orbits-v6.tex) · [Download the proofs and verification code (ZIP)](https://github.com/Mgmiu/weighted-orbit-certificates/raw/main/large-orbits-v6.zip)

A fractional triangle decomposition assigns nonnegative weights to triangles so that the weights on every edge sum to one. Suppose the three parts have size $n$ and each vertex $v$ has the same number $d(v)\ge 3n/4$ of neighbours in each of the two other parts. How much symmetry suffices for such a decomposition?

Fix a group of automorphisms preserving each part. Choose one orbit in each part and let $q$ be the smallest of their three proportions. The other orbits are called small. Their number is unrestricted.

## Main result

A fractional triangle decomposition exists whenever

$$q \ge 1-p_\ast \approx 0.6983041264,\qquad 1-5p_\ast+8p_\ast^2-8p_\ast^3=0,\quad 0<p_\ast<1/3.$$

Theorem Z constructs a certificate that assigns zero mass to every triple of small orbits. The threshold is sharp **for this restriction on the certificate**. Below it, a certificate that allows positive mass may still work.

## What changes at two thirds?

- **Sections 3–4.** At $q\ge 2/3$, Theorem X applies if every small orbit has density at least $3/4$ to each of the two opposite distinguished orbits. Theorems P and P′ give further sufficient conditions for regular graphs.
- **Section 5.** A regular example with 384 vertices per part admits a certificate but rules out every choice of parameters in a proposed two-parameter formula.
- **Sections 6–7.** For matched profiles with a common diagonal density, the exact uniform coefficient interval for the minimum-based formula is $[9/8,27/7]$. A smaller sufficient interval applies to certain unequal profiles.

Whether $q\ge 2/3$ suffices without additional assumptions remains open in this work. Neither paper settles the general $3n/4$ problem or the Daykin–Häggkvist conjecture.

## Companion paper on two orbits

[Weighted Orbit Certificates for Fractional Triangle Decompositions of Balanced Tripartite Graphs (PDF)](Weighted-Orbit-Certificates.pdf) · [Source](weighted-orbits.tex) · [Checks](verify_orbits.py)

The earlier main theorem assumes a common degree $d\ge 3n/4$ and at most two orbits in each part, with no restriction on their relative sizes. It covers two equal orbits per part, where $q=1/2$ for that action. The new paper allows more orbits and, in Theorems Z and X, varying degrees. The two papers thus cover different hypotheses.

## Reproduce the computations

The [v6 ZIP](https://github.com/Mgmiu/weighted-orbit-certificates/raw/main/large-orbits-v6.zip) contains the manuscript, source, seven Chinese proof chapters, Python scripts, reference output and SHA-256 manifest. Extract the ZIP and run the following command from the extracted directory with Python 3.9 or later and assertions enabled.

```sh
python -B verify.py
```

Compare the output with `expected.txt`. Section 8 separates the exact polynomial calculations used in the proofs from the sample tests. A successful run checks those calculations. It does not independently verify the mathematical reductions.

For the earlier paper, run `python -B verify_orbits.py` at the repository root. Both programs use only the Python standard library. To build either paper, copy its LaTeX source to a clean directory and run pdfLaTeX twice on it.

中文证明和复现指南已收录在 [v6 压缩包](https://github.com/Mgmiu/weighted-orbit-certificates/raw/main/large-orbits-v6.zip) 中。解压后请先阅读 `README.md` 和 `Checks.zh.md`。

## Research status

Both papers are working drafts and have not undergone independent expert review or peer review. AI tools assisted with the mathematical derivations, verification programs and writing. Corrections and related references are welcome through [GitHub Issues](https://github.com/Mgmiu/weighted-orbit-certificates/issues).
