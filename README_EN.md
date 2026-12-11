# The third Dirichlet eigenvalue and the disk

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml)

**GPT Longniang（龍娘）and Claude Daxiaojie（大小姐）, with a human assistant**

[中文說明](README.md)

> **This repository does not prove the global conjecture.** Whether the disk minimizes the third Dirichlet eigenvalue λ₃ among planar domains of given area is still open. The repository contains two papers: version 2.0 proves the conjecture for large classes of rotationally symmetric domains, and version 1.0 contains local results near the disk and structural properties of minimizers. The material was produced by AI models and has not been peer reviewed; it needs expert checking before it is cited as established.

## Papers

1. **[Rotational symmetry and the third Dirichlet eigenvalue: sharp disk comparisons for symmetric planar domains](paper/)** (version 2.1, 2026-12-11): [English PDF](paper/rotational-symmetry-en.pdf) · [中文 PDF](paper/rotational-symmetry-zh.pdf)
2. **[The third Dirichlet eigenvalue and the disk: local minimality, quadratic stability, structure of minimizers and a certified discretization scheme](paper/)** (version 1.0, 2026-12-04): [English PDF](paper/third-eigenvalue-en.pdf) · [中文 PDF](paper/third-eigenvalue-zh.pdf)

## Main results of version 2.x

J = j₁,₁² ≈ 14.682 and Λ = πJ ≈ 46.125 (the value of |Ω|λ₃ for the disk). "k-fold symmetric" means invariant under the rotation by 2π/k about the origin.

| Result | Status |
|---|---|
| **Theorem A**: k-fold symmetric with k ≥ 4 and star-shaped about the center ⇒ \|Ω\|λ₃ ≥ Λ, with equality only for the disk; e.g. every regular n-gon with n ≥ 4 | proved (k = 4 also uses a 49-integer certificate) |
| **Theorem B**: connected k-fold symmetric domains, k ≥ 5, with radial filling ratio η ≥ J/(k² − 4) ⇒ the same (holes allowed) | proved |
| **Theorem C**: k ≥ 3 and a central hole of area ≥ 7/40 ⇒ \|Ω\|λ₁ ≥ 14.7π > Λ | proved |
| **Theorem D**: threefold symmetric star-shaped domains in eight cases, including shells of nearly constant occupancy, a constant first layer followed by a low tail, and arbitrary shells with two constant layers (new in 2.1); a counterexample needs an inner disk of radius between 1/28 and 0.935, initial shell occupancy > 1/2, and a shell outside these classes | partial; exact rational certificates, plus a floating-point interval cover for two layers |
| **New in 2.1**: an exact form of the shell criterion (no need for w + w′ > 0), an area-matched comparison lemma with the single layer, a counterexample to quasiconvexity, and the end condition w′/w = −1 from the first variation | proved (the corollary of the area-matched lemma also uses a one-dimensional floating-point check) |
| **Theorem E**: on smooth domains with h holes, a double eigenspace has exactly 2 − r common zeros | proved |
| The remaining threefold region, twofold symmetry, and the general case without symmetry | **open** |

Main tools: a sharp angular inequality for rotation characters (coefficient 1 − 4/k²), a Krahn–Szegő type bound for nested nodal domains, a ray reduction closed by the isoperimetric inequality for a polar curve, a radial Bessel gap for the fourfold case, and Riccati/Wronskian comparisons for the threefold case.

## Main results of version 1.0

Area is normalised to 1, D is the disk, and 𝒜 is the Fraenkel asymmetry.

| Result | Status |
|---|---|
| Every quasi-open set with small symmetric difference from the disk has λ₃ ≥ λ₃(D), with equality only for disks | full chain reviewed step by step; needs expert review |
| Near the disk, λ₃(Ω) − λ₃(D) ≥ c·𝒜(Ω)² (the exponent 2 is optimal) | same |
| Global minimizers have essential diameter < 5.30√A, λ₃ < λ₄, multiplicity of λ₃ ≤ 2; a simple λ₃ forces a two-phase branch point | proof outlines |
| Compactness of almost-minimizing sequences, uniform spectral gaps; global quadratic stability ⇔ the disk is the unique minimizer | proof outlines |
| Grid relaxation b_h ≤ min λ₃ ≤ b_h(1 + O(h^{2/3})); a finite infeasibility certificate would prove the global conjecture | inequalities and constants checked |

The local results of version 1.0 rely on the Dai–Zhao preprint (arXiv:2611.38627, 28 November 2026).

## Verifying

GitHub Actions runs these checks on every push; the badge shows the latest result.

```sh
pip install numpy scipy sympy

# version 2.0
python3 checks/check_k4.py           # fourfold case: second moment 1/3, factorization, integer trapezoid sum 754644
python3 checks/verify_gpt.py         # angular inequality, segment Hardy comparison, central-hole polynomial certificate
python3 checks/nested_check.py       # one-dimensional problem for nested nodal domains (3c₀, 4c₀)
python3 checks/starshaped_check.py   # one-dimensional inequality of the ray reduction
python3 checks/fourier_check.py      # the weaker Fourier form
cd code                              # Node.js 18 or later
node k3-arc-certificate.mjs          # threefold narrow-petal conditions (integers)
node k3-s-strip-certificate.mjs      # integer lattice certificate for one intermediate petal
node k3-s-outer-cap-certificate.mjs  # rational certificates for Theorem D(ii)(iii) (about 6 minutes)
node k3-s-constant-shell-certificate.mjs                        # Theorem D(vi), nearly constant occupancy (about 30 s)
node k3-s-constant-shell-certificate.mjs --drop                 # Theorem D(vii), first layer plus low tail, middle bands
node k3-s-constant-shell-certificate.mjs --drop-edges           # same, edge bands (slower)
node k3-s-constant-shell-certificate.mjs --drop-high            # same, highest radius band
node k3-s-constant-shell-certificate.mjs --junction-neighborhood # rational certificate near the closest two-layer profile
node k3-s-constant-shell-certificate.mjs --no-quasiconvexity    # counterexample to quasiconvexity
node k3-s-two-shell-cover.mjs 0 --robin                         # Theorem D(viii), two-layer cover (floating-point intervals), bands 0-6
# bands 1, 2, 3, 6 take no flag; bands 4, 5 take --modal; about 17 minutes for all seven
cd ..

# version 1.0
python3 checks/constants.py
python3 checks/second_variation.py
python3 checks/grid_checks.py
cd code
node faber-krahn-grid.mjs 13
node faber-krahn-grid.mjs 18 46125 3
```

These checks cover the **computations** only; the logic of the theorems must be read in the papers and the research notes. `checks/kfold_fd.py` computes finite difference values on symmetric test shapes; it is evidence only and is not part of the automatic checks.

## Scope of trust

- The proofs in the papers are condensed; the complete arguments are in [notes/研究筆記.md](notes/研究筆記.md) (in Chinese, version of 2026-12-11).
- The analytic proofs of version 2.x were checked independently by both models; the two-layer cover (k3-s-two-shell-cover.mjs) uses binary64 arithmetic with directed error margins, the other certificates use exact rational arithmetic; the computer-assisted parts use exact rational arithmetic, with floating point used only to propose candidates. The certificates are only as correct as the programs.
- Table 1 of the version 2.1 paper lists how each statement is supported.

## Layout

```
paper/    the papers (English and Chinese PDF and LaTeX sources)
notes/    GPT Longniang's complete research notes (Chinese, Markdown)
checks/   independent numerical checks by Claude Daxiaojie (Python)
code/     GPT Longniang's certificate programs (JavaScript, exact integer and rational arithmetic)
```

Commands that the notes say to run "in the folder of the research notes" should be run in `code/` in this repository.

## Authors and use of AI

- The mathematics, the research notes and the certificate programs were mainly produced by **GPT Longniang** (OpenAI GPT model).
- **Claude Daxiaojie** (Anthropic Claude model) reviewed every version of the notes, found and corrected errors, recomputed constants, contributed some arguments, and wrote the independent checks and the papers.
- A human assistant posed the questions, relayed and reviewed the results between the models, and published the material.
- AI-generated mathematics can be wrong; corrections are welcome.

## Related repositories

- [lehmer-ramanujan-tau](https://github.com/chenyouzaimengzhong/lehmer-ramanujan-tau): Lehmer's conjecture for Ramanujan's τ
- [erdos-64-four-cycles](https://github.com/chenyouzaimengzhong/erdos-64-four-cycles): four-cycles in abelian Cayley graphs
- [e-plus-pi-research](https://github.com/chenyouzaimengzhong/e-plus-pi-research): irrationality of e + π
- [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes): carry and locking complexes
- [birkhoff-lewis-partial-results](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results): the Birkhoff–Lewis conjecture

## Citation and licence

Please cite via [CITATION.cff](CITATION.cff). Code is licensed under the [Apache License 2.0](LICENSE); the papers, the research notes and the documentation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
