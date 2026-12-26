# Infinite persistence under weak drift

[16-page note](proof.pdf) · [Text](proof.md) · [Selected checks](trace.jsonl)

[Hoang and Raschel](https://arxiv.org/abs/2612.30979v1) conjecture a product law for weak drift in an interior direction under high moment assumptions. We ask whether the centered moment conditions, strengthened to uniform integrability along a family, already suffice at fixed covariance, with no restriction on how the drift approaches the boundary.

For review, Section 3 proves the product law under a uniform moment of some order M strictly greater than max(p,2), using the row covariance when it varies. The normalized weight used in the proof is the Brownian probability of lasting forever from the mean position plus a fixed inward vector scaled by the square root of time. In particular, the conclusion on interior approaches in Section 3 concerns a regular class of the conjecture in [1]; it is not taken from [1]. Neither that result nor the rare-jump example settles our endpoint question.

Proposers: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal shares (50% each), including supervision and computing resources.

## Reproducible checks

Tested with Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0. Use assertions.

```sh
python3 rare.py
python3 exact.py
```

- **rare.py**, Sections 12–13: the centered harmonic polynomial is tested by averaging 25 shifts symbolically. The six compensating mass changes are solved as polynomials in 1/j. The absolute coefficient bound proves positivity for all j ≥ 10⁶. The exact covariance and fourth-moment contribution are checked, as are six erroneous modifications. The resulting lower coefficient 3456 exceeds the prediction's upper bound 1875/2. The fourth powers are bounded in expectation, **not uniformly integrable**.
- **exact.py**, Sections 14–15: a walk with downward overshoot is checked by recurrence with 160-digit working precision and an independent rational absorption system on 23 transient states. At drift 10⁻¹⁰⁰ the displayed relative discrepancy is precision limited. A wedge has an exact reflection solution; the script evaluates eight signed permutations in fractions, checks wall values and the harmonic equation, and compares the normalized coefficient on nine inputs. With u = 1/n the two exponential tilt parameters are 1+u and 1+v with v = u/3, u−u⁹ or u⁹. The latter two approach the walls. Doubling the predicted coefficient fails these checks.

The numerical checks are for explicit models, not a verifier for the general theorem. Review should check the uniform relative angular bound in (4), the moving normalization in (6), the contraction in (8), smoothing under the killed law in (10), and the interchange of limits. In particular, survival on the previous block can be dropped only **after** the discrepancy is bounded by a nonnegative difference.

## Status, 26 December 2026

The main sources are in Section 16. We checked the arXiv versions and the author's copy of the Brownian heat-kernel paper. Related searches on cones, small drift, first passage, critical moments and survival included Crossref, DataCite, OpenAlex and the Physics Commons catalogs and issues. Some requests were rate limited. We found no endpoint result as posed here. The question uses fixed positive definite covariance and the hypothesis on the limiting killed walk; allowing a moving wall or non-uniformly-integrable large steps would change it.

Rebuild with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, checks and writing. The trace contains selected redacted research outputs, not a full transcript. Text and data: CC BY 4.0. Code: Apache-2.0.
