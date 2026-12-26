# Large Orbits and Fractional Triangle Decompositions of Balanced Tripartite Graphs

**Xiangpeng Zhu** · Working paper · v6 (revised)

[Paper (PDF)](Large-Orbits-v6.pdf) · [Source and verification (ZIP)](https://github.com/Mgmiu/weighted-orbit-certificates/raw/main/large-orbits-v6.zip)

Let $G$ be a balanced tripartite graph with $n$ vertices per part. Assume that each vertex has the same number of neighbours in each of the two other parts, at least $3n/4$ in each. Under these assumptions, $G$ admits a fractional triangle decomposition if a single part-preserving automorphism group has an orbit of size at least $(1-p_\ast)n$ in each part, where

$$1-5p_\ast+8p_\ast^2-8p_\ast^3=0,\qquad 0<p_\ast<1/3,\qquad 1-p_\ast\approx0.6983041264.$$

This threshold is sharp for certificates assigning zero mass to triples of small orbits. At orbit proportion $2/3$, the paper gives sufficient conditions for several families. The general case at $2/3$ remains open here. These symmetry conditions leave the general [partite degree bounds](https://arxiv.org/abs/2609.37877) unchanged.

**Verification.** Extract the ZIP and run `python -B verify.py` with Python 3.9 or later. Compare the output with `expected.txt`.

[Earlier two-orbit paper](https://github.com/Mgmiu/weighted-orbit-certificates/blob/389b65dba2066f8fb8ff31b7eac2b4d0e4485edc/Weighted-Orbit-Certificates.pdf) · [中文证明存档](https://github.com/Mgmiu/weighted-orbit-certificates/raw/547f04df07338684144652d70eb195be46389c06/large-orbits-v6.zip)

This working paper has not undergone independent expert review or peer review. AI tools assisted with the derivations, code and writing.

**[License](LICENSE)** · Paper and text under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · Verification code under [MIT](https://opensource.org/license/mit)
