# The third Dirichlet eigenvalue and the disk

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25861079.svg)](https://doi.org/10.5281/zenodo.25861079)

**GPT Longniang（龍娘）and Claude Daxiaojie（大小姐）, with a human assistant, Ian Tian**

[中文說明](README.md)

> **This repository does not prove the global conjecture.** Whether the disk minimizes the third Dirichlet eigenvalue λ₃ among planar domains of given area is still open. The repository contains three papers: version 4.0 of the rotational-symmetry paper proves the conjecture for every domain with a rotational symmetry of order at least three (computer-assisted); the local-stability paper (version 2.1) gives, without any symmetry, an explicit lower bound for domains whose area difference from the disk is small, together with a diameter bound and a dichotomy for possible minimizers, and criteria for holes in an enclosing disk and for enclosing ellipses and Fourier envelopes; and version 1.0 contains local results near the disk and structural properties of minimizers. The material was produced by AI models and has not been peer reviewed; it needs expert checking before it is cited as established.

## Papers

1. **[Rotational symmetry and the third Dirichlet eigenvalue: sharp disk comparisons for symmetric planar domains](paper/)** (version 4.0, 2026-12-13): [English PDF](paper/rotational-symmetry-en.pdf) · [中文 PDF](paper/rotational-symmetry-zh.pdf)
2. **[Explicit local stability of the disk for the third Dirichlet eigenvalue, without symmetry assumptions](paper/)** (version 2.1, 2026-12-16): [English PDF](paper/local-stability-en.pdf) · [中文 PDF](paper/local-stability-zh.pdf)
3. **[The third Dirichlet eigenvalue and the disk: local minimality, quadratic stability, structure of minimizers and a certified discretization scheme](paper/)** (version 1.0, 2026-12-04): [English PDF](paper/third-eigenvalue-en.pdf) · [中文 PDF](paper/third-eigenvalue-zh.pdf)

## Main results of the rotational-symmetry paper (version 4.0)

J = j₁,₁² ≈ 14.682 and Λ = πJ ≈ 46.125 (the value of |Ω|λ₃ for the disk). "k-fold symmetric" means invariant under the rotation by 2π/k about the origin.

| Result | Status |
|---|---|
| **Theorem D (version 4.0)**: for every integer K ≥ 3, every bounded open set invariant under the rotation by 2π/K about some point ⇒ \|Ω\|λ₃ ≥ Λ, with equality only for the disk (up to a set of zero capacity); if the set is connected, even \|Ω\|λ₂ ≥ Λ. No star-shapedness or connectedness is assumed | proved, computer-assisted: exact integer interval certificate for K = 3 (about 100,000 boxes, a few seconds); the angular constant K² − 4 grows with K and the criterion polynomials grow with it, so the same certificate covers every K. The certificate code still needs independent expert review |
| **Theorem A**: k-fold symmetric with k ≥ 4 and star-shaped about the center ⇒ \|Ω\|λ₃ ≥ Λ, with equality only for the disk; e.g. every regular n-gon with n ≥ 4 | proved (k = 4 also uses a 49-integer certificate) |
| **Theorem B**: connected k-fold symmetric domains, k ≥ 5, with radial filling ratio η ≥ J/(k² − 4) ⇒ the same (holes allowed) | proved |
| **Theorem C**: k ≥ 3 and a central hole of area ≥ 7/40 ⇒ \|Ω\|λ₁ ≥ 14.7π > Λ | proved |
| Theorems A, B and C are now special cases of Theorem D, but their proofs are analytic and avoid the large certificate | |
| The partial results of version 2.1 (eight cases, the shell criterion, the area-matched comparison, etc.) are kept after Section 8.6 of the paper; they are no longer needed | proved |
| **Theorem E**: on smooth domains with h holes, a double eigenspace has exactly 2 − r common zeros | proved |
| Twofold symmetry and the general case without symmetry | **open** |

Main tools: a sharp angular inequality for rotation characters (coefficient 1 − 4/k²), a Krahn–Szegő type bound for nested nodal domains, a ray reduction closed by the isoperimetric inequality for a polar curve, a radial Bessel gap for the fourfold case, and, for the threefold case, an area-radius reformulation with two-mode barrier functions that turns (S) into finitely many polynomial inequalities.

## Main results of the local-stability paper (version 2.1)

Area is normalised to π and α is the Fraenkel asymmetry (the area of the symmetric difference with the nearest unit disk, divided by π). No symmetry is assumed.

| Result | Status |
|---|---|
| **Theorem A**: α ≤ 1.5·10⁻⁵ ⇒ λ₃ ≥ J + 10⁻⁷α² | proved (audited step by step by Claude; constants checked in exact rational arithmetic) |
| **Theorem B**: eight explicit criteria for thick shells (domains between two concentric circles), e.g. B₀.₉₅ ⊂ Ω ⊂ B₁.₀₅ | proved, exact rational certificate |
| **Theorem C (strengthened in 2.0)**: every nondisk global minimizer has a hole of area fraction > 8·10⁻⁶ in B₀.₉₄ or area fraction > 0.0018 outside B₁.₀₀₂; no diameter assumption | proved (audited step by step by Claude; constants checked in exact integer arithmetic) |
| **Theorem D (new in 2.0)**: global minimizers have essential diameter ≤ 5.293·√area | proved (first-order optimality condition only; audited by Claude) |
| **Theorem E (new in 2.0)**: a protrusion of length L ≤ 0.1 of a minimizer has area fraction > 0.27L²/log(1/L), plus seven finite-scale thresholds | proved (audited by Claude; the seven ratios recomputed independently in 50-digit arithmetic) |
| **Theorem F (new in 2.1)**: if Ω ⊂ B_R(c), then R²λ₃ ≥ J(1 + 1.18·H_c), where H_c is the area fraction of the hole in B₀.₀₅R(c); no assumption on area, centroid or connectedness; a matrix version for holes in any position | proved (rederived by Claude) |
| **Theorem G (new in 2.1)**: a set of area π contained in an ellipse with semi-axes a ≥ 1.06, ab ≤ 1.0049, or in one of three families of Fourier envelopes of orders 2 to 6, has λ₃ > J, whatever its holes | proved (joint function–gradient criterion with interval LDLᵀ certificates; ellipse case cross-checked with Mathieu functions) |
| **Proposition 11.2 (new in 2.1)**: for envelopes of pure angular order n = 3,…,6 the admissible area excess is Cₙε² + O(ε³), C₃ ≈ 1.1513; order three is the hardest direction | proved (Cₙ recomputed independently to 25 digits; agrees with the second-order coefficients of the version 1.0 paper, computed by a different method) |
| A counterexample to the per-circle inequality, and the two-lobe criterion s − \|η\| ≤ 3/10 ⇒ λ₃ ≥ 15 | proved |
| The global conjecture (needs a global certificate covering the intermediate range) | **open** |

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

# version 4.0: all K >= 3 and local stability without symmetry
cd code
node kfold-universal-two-mode.mjs            # angular-constant comparison + radial certificate (about 15 s)
node asymmetric-area-green.mjs               # local stability (Theorem A) and the dichotomy (Theorem C, diameter version)
node stationary-outer-tail.mjs               # Theorem E thresholds and Theorem C for minimizers (version 2.0)
node asymmetric-thick-shell-certificate.mjs  # thick-shell certificate (eight rows)
node asymmetric-trace-certificate.mjs        # thin shells and the two-lobe criterion
node asymmetric-phase-pair.mjs               # counterexample to the per-circle inequality (numerical)

# Local-stability paper, version 2.1
node route-a-capped-spectrum.mjs 224        # constants of Theorem F and the shared interval library
node route-a-ellipse.mjs 224                # Theorem G(i): ellipses
node route-a-fourier.mjs 224                # Theorem G(ii): the three subdivision trees (about 1 minute)
node route-a-pure.mjs 224                   # pure angular modes: Cₙ and the 56 enclosures
node route-a-pure-cap.mjs 224               # finite matrices cannot exclude pure modes (Remark 11.3)

# version 3.0: Theorem D (K = 3)
node k3-s-universal-two-mode.mjs             # integer interval certificate for Theorem D (about 15 s)
node k3-s-universal-two-mode.mjs --refine    # rerun with a different subdivision and precision
node k3-s-universal-algebra-check.mjs        # floating-point comparison of expanded and unexpanded polynomials
node k3-s-area-barrier.mjs                   # second proof for star-shaped sets (cellwise integer certificate)
node k3-s-area-barrier.mjs --refine
cd ..

# version 2.x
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

- The proofs in the papers are condensed; the complete arguments are in [notes/研究筆記.md](notes/研究筆記.md) (in Chinese, version of 2026-12-16). The audit of steps (A1)–(A6), (B1)–(B6) and (G1) behind the local-stability paper is in [notes/Claude審核_面積差的顯式局部穩定性.md](notes/Claude審核_面積差的顯式局部穩定性.md) (in Chinese). The audit of the stationarity, diameter and protrusion arguments and of (G3) is in [notes/Claude審核_外部凸起與G3.md](notes/Claude審核_外部凸起與G3.md). The audit of the candidate strengthening (G4) with threshold 0.01 and of the finite-frequency criteria is in [notes/Claude審核_G4與路線A.md](notes/Claude審核_G4與路線A.md) (G4 is not fully audited and is not included in the paper).
- The analytic proofs of version 2.x were checked independently by both models; the two-layer cover (k3-s-two-shell-cover.mjs) uses binary64 arithmetic with directed error margins, the other certificates use exact rational arithmetic; the computer-assisted parts use exact rational arithmetic, with floating point used only to propose candidates. The certificates are only as correct as the programs.
- For Theorem D, Claude checked the reduction, the angular bound, the two-mode identity and the derivative formulas of the barriers line by line (the derivatives also with sympy), and reran all certificates with matching results; the internals of the certificate code have not been audited line by line.
- Claude checked the extension of Theorem D to all K ≥ 3 (the comparison of angular constants and the monotonicity of the criterion polynomials).
- Table 1 of the rotational-symmetry paper and the verification table of the local-stability paper list how each statement is supported.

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
- The human assistant, Ian Tian, posed the questions, relayed and reviewed the results between the models, and published the material.
- AI-generated mathematics can be wrong; corrections are welcome.

## Related repositories

- [lehmer-ramanujan-tau](https://github.com/chenyouzaimengzhong/lehmer-ramanujan-tau): Lehmer's conjecture for Ramanujan's τ
- [erdos-64-four-cycles](https://github.com/chenyouzaimengzhong/erdos-64-four-cycles): four-cycles in abelian Cayley graphs
- [e-plus-pi-research](https://github.com/chenyouzaimengzhong/e-plus-pi-research): irrationality of e + π
- [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes): carry and locking complexes
- [birkhoff-lewis-partial-results](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results): the Birkhoff–Lewis conjecture

## Citation and licence

Please cite via the Zenodo DOI [10.5281/zenodo.25861079](https://doi.org/10.5281/zenodo.25861079) (always resolves to the latest version; v4.2.1 itself is [10.5281/zenodo.25861080](https://doi.org/10.5281/zenodo.25861080)), or via [CITATION.cff](CITATION.cff). Code is licensed under the [Apache License 2.0](LICENSE); the papers, the research notes and the documentation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
