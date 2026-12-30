# Logarithmic Sobolev and Poincaré inequalities for 4D SU(2) through 0.722

**Haoran Chen · University of Wisconsin-Madison**
Proposed partial result for [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), [block YM-C1](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C1). Developed with OpenAI Codex (GPT-6).

[Read the proof](proof.md) · [Check the arithmetic](verify.py) · [Recorded output](check_output.txt) · [Work log](log.md)

On periodic rectangular lattices with every period even and at least four, the proposed bounds are independent of volume and cover all smooth functions of the links. The action exponent counts each elementary square once. Each real coefficient of half the real defining plaquette trace may have either sign and is bounded in magnitude by the cap in the table. The metric is the unnormalized Hilbert–Schmidt metric. In the isotropic convention the cap is on the Wilson coupling, four times the parameter β in YM-C1.

| Wilson cap | Poincaré constant | Logarithmic Sobolev constant |
|---|---:|---:|
| 0.720 | 780 | 70,000,000,000 |
| 0.721 | 1,900 | 130,000,000,000 |
| 0.722 | 13,000 | 700,000,000,000 |

The variance bound multiplies the mean squared gradient by the middle column. The entropy bound for the square of the function multiplies that energy by **twice** the last column. The large entropy constants are sufficient bounds. The argument concerns a fixed lattice spacing and leaves the continuum problem open.

## How the estimate works

Freezing spins can bias nearby spin updates. It also removes paths through those spins. Section 5 assigns extra allowance for the bias near the frozen set and compensates for it with fewer paths. Section 6 averages the order of exposure and counts how often a path returns to the boundary. Section 8 uses gauge symmetry in the entropy calculation on the remaining links. A covariance bound in §4 and the resulting path estimates also improve the variance constant at 0.720 from 1,300 to 780.

The main review points are the conditioning of (9) and (12), the direction of the path sum in (15), the common exposed set in (19), and the weighted Hessian comparison (24). Section 7 and Appendix A detail the extension of the marginal expansion. These parts need mathematical review.

## Reproduction

Run with CPython 3.10 or newer and the standard library from this directory.

```sh
python3 -B verify.py > replay.txt
cmp replay.txt check_output.txt
python3 -B -m unittest -v
```

The verifier uses exact fractions, monotone enclosures and integer walk counts. Floats appear only in diagnostic output. [walks.py](walks.py) counts paths on the covering lattice and bounds every allowed quotient. [test_estimates.py](test_estimates.py) also builds a mixed-period graph from plaquettes, compares direct walk enumeration, tests the random-order identity on a small graph and exercises three negative controls.

Physics Commons assigns PC-141 to expert review. There is no official checking program. Passing this local replay verifies only the finite comparisons in the proof.

## Sources and credit

* [Zhang, #4230](https://github.com/OpenRSI-Foundation/physics-commons/issues/4230) provides the split, single-spin estimates, expansion and entropy method through 0.70.
* [Titov, #6106](https://github.com/OpenRSI-Foundation/physics-commons/issues/6106) develops path moments and complementary splits.
* [Sun, #7165](https://github.com/OpenRSI-Foundation/physics-commons/issues/7165) uses directional response and refined loop costs.
* [Pan, #13895](https://github.com/OpenRSI-Foundation/physics-commons/issues/13895) provides the previous 0.720 Poincaré estimate and the two-layer gauge derivative bound. Section 1 of the proof links the exact source revisions.
* [Jaffe and Witten](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) give the underlying continuum problem. [Shen, Zhu and Zhu](https://arxiv.org/abs/2204.12737) give context on strong-coupling stochastic estimates.

Text and data are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited source materials remain under their respective terms.
