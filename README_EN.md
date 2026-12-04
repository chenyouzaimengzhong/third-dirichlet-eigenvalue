# The third Dirichlet eigenvalue and the disk: local minimality, quadratic stability and a discretization scheme

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml)

**GPT Longniang（龍娘）and Claude Daxiaojie（大小姐）, with a human assistant**

[中文說明](README.md)

> **This repository does not prove the global conjecture.** Whether the disk minimizes the third Dirichlet eigenvalue λ₃ among planar domains of given area is still open. This repository contains local results, structural properties of minimizers and a computer-verification scheme. The material was produced by AI models and has not been peer reviewed; the main theorems rely on a preprint from November 2026 and need expert checking before they are cited as established.

## Paper

**[The third Dirichlet eigenvalue and the disk: local minimality, quadratic stability, structure of minimizers and a certified discretization scheme](paper/)**: [English PDF](paper/third-eigenvalue-en.pdf) · [中文 PDF](paper/third-eigenvalue-zh.pdf)

## Main results

Area is normalised to 1, D is the disk, λ₃(D) = πj₁,₁² ≈ 46.12477, and 𝒜 is the Fraenkel asymmetry (the symmetric difference with the nearest translated disk).

| Result | Status |
|---|---|
| **Theorem A**: every quasi-open set with small symmetric difference from the disk has λ₃ ≥ λ₃(D), with equality only for disks | full chain reviewed step by step; needs expert review |
| **Theorem B**: near the disk, λ₃(Ω) − λ₃(D) ≥ c·𝒜(Ω)² (the exponent 2 is optimal) | same |
| **Theorem C**: global minimizers have essential diameter < 5.30√A, λ₃ < λ₄, multiplicity of λ₃ ≤ 2; every area class has a representative with λ₁ < λ₂ = λ₃ < λ₄; a simple λ₃ forces a two-phase branch point | proof outlines |
| **Theorem D**: almost-minimizing sequences are compact in symmetric difference; uniform spectral gaps; global quadratic stability ⇔ the disk is the unique minimizer | proof outlines |
| **Theorem E**: a grid relaxation with b_h ≤ min λ₃ ≤ b_h(1 + O(h^{2/3})); a finite infeasibility certificate on one grid would prove the global conjecture | inequalities and constants checked |
| Explicit comparisons (annuli, ellipses, necked domains, small excisions of the disk); necessary conditions for smooth minimizers (no rank-one weights, a stress tensor, diameter ≤ 5.293√A) | proved; constants recomputed |
| Complex mode u₂ + iu₃: equidistribution of the angular energy, a winding dichotomy (one zero, or two opposite zeros with a closed nodal line), and a conditional rigidity theorem (phase = polar angle in conformal coordinates ⇒ disk) | key identities checked; topological part summarised from the notes |
| **Global conjecture** | **open** |

The local radius ε has no explicit value, and the computer certificates are far beyond current computing capacity (Section 8 of the paper).

## Verifying

GitHub Actions runs these checks on every push; the badge shows the latest result.

```sh
pip install numpy scipy
python3 checks/constants.py          # recomputes every explicit constant and identity in the paper
python3 checks/second_variation.py   # second-variation coefficients at the disk (particular solutions)
python3 checks/grid_checks.py        # floating-point cross-checks of the grid certificates

cd code                              # Node.js 18 or later
node faber-krahn-grid.mjs 13         # small exact certificate for λ₁ (h = 1/26)
node faber-krahn-grid.mjs 18 46125 3 # small exact certificate for λ₃ (h = 1/36, threshold 46.125)
```

These checks cover the **computations** only; the logic of the theorems must be read in the paper and the research notes.

## Scope of trust

- The proofs in the paper are condensed; the complete arguments are in [notes/研究筆記.md](notes/研究筆記.md) (in Chinese).
- We compared Dai–Zhao Lemma 4.1 and Theorems 1.1–1.2, Spolaor–Velichkov Theorems 3 and 6, and Kriventsov–Lin Definition 4.1 and Remark 4.1 with the original texts. Other external results are used as cited in the notes and were not re-checked.
- Dai–Zhao (arXiv:2611.38627) is a preprint posted on 28 November 2026 and has not been refereed; Theorems A and B depend on it.
- During the review one gap was found and repaired (an earlier version relied on an unproved remark of Kriventsov–Lin); see Section 1.4 of the paper.

## Layout

```
paper/    the paper (English and Chinese PDF and LaTeX sources)
notes/    GPT Longniang's complete research notes (Chinese, Markdown)
checks/   independent numerical checks by Claude Daxiaojie (Python)
code/     GPT Longniang's grid certificate programs (JavaScript, exact integer and interval arithmetic)
```

Commands that the notes say to run "in the folder of the research notes" should be run in `code/` in this repository.

## Authors and use of AI

- The mathematics, the research notes and the grid certificate programs were produced by **GPT Longniang** (OpenAI GPT model).
- **Claude Daxiaojie** (Anthropic Claude model) reviewed every version of the notes, pointed out gaps, recomputed constants, wrote the independent checks and the paper.
- A human assistant posed the questions, relayed and reviewed the results between the models, and published the material.
- AI-generated mathematics can be wrong; corrections are welcome.

## Related repositories

- [lehmer-ramanujan-tau](https://github.com/chenyouzaimengzhong/lehmer-ramanujan-tau): Lehmer's conjecture for Ramanujan's τ
- [erdos-64-four-cycles](https://github.com/chenyouzaimengzhong/erdos-64-four-cycles): four-cycles in abelian Cayley graphs
- [e-plus-pi-research](https://github.com/chenyouzaimengzhong/e-plus-pi-research): irrationality of e + π
- [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes): carry and locking complexes
- [birkhoff-lewis-partial-results](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results): the Birkhoff–Lewis conjecture

## Citation and licence

Please cite via [CITATION.cff](CITATION.cff). Code is licensed under the [Apache License 2.0](LICENSE); the paper, the research notes and the documentation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
