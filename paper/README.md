# Paper: Mesh grading and $H^1$-stability of the $L^2$ projection: shape-regular planar counterexamples and the exact threshold on the line

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources

Notes are in the thinking-space folder (`~/devel/claude-thinking-space`, files `NNN-*.md`), cited as note:line as they stood on 10 December 2026 (~05:40 UTC; note 318 and the Section 8 rewrite of Draft 2, ~06:40 UTC). Reviews are the monitor session's reports in `reports/`.

| paper | source |
|---|---|
| Mesh definition, tiling, areas, shape regularity (Sec. 2) | 312:7–9 |
| Theorem 2 (γ = 6, (2, 10), N₀ ≥ 4 even, n ≥ 4) | 312:13; 310:122–126 (N₀ ≥ 4 correction at 310:122, 312:13) |
| Theorem 3(a), 3(b) | 312:15; 311:148–154; 311:166–end (B′) |
| Computed rates 1.0377, 1.0066, 1.0087 | 312:17; 303:466–484 (round 14 table) |
| Lemma 9 (choice of v) | 312:21 |
| Elimination, eq. (1) | 312:23–29 |
| Bottom strip | 312:31 |
| Top line, ρ, eq. (2) | 312:33 |
| Lemma 10 (gradient controls a line) | 312:42 |
| Symbols, emb, Φ, Lemma 11, start, enclosure, growth step (both forms), Prop. 12 | 312:35–40 and 312:60–82 (Step 3 in full); 310:13–20; 311:11–18 |
| Exact verification on the circle (Sec. 6) | 310:20; 312:80 |
| Table 2 (certificate data) | code/lamb/cert210_check.out, cert210b_check.out, cert5_check.out, cert5b_check.out; JSON files |
| Conclusion of the proof (Sec. 7) | 312:44–46 |
| Remark 5 (affine images) | 312:84–98; angles recomputed by `code/own/affine.py` |
| Remark 7 (uniform fans: unstable γ ≥ 7, stable γ = 2…6) | 286:30; 300:77–78; reports/monitor-2026-12-10-0000.md §3, monitor-2026-12-10-0055.md (owner action a) |
| Remark 7 (ratio 4 best rate .7746, search size) | 303:464 (held after round 13); 312:58 |
| Remark 8 (neighbour ratios 1.03γ, 1.15γ, 1.12γ; γ^{3/2}) | 317:44–56 (agent); recomputed by `code/own/neigh.py` |
| Sec. 8 setting, s_K, Λ_K, closed form of γ_c(K) | 318:7–9 |
| Element form (eq. (5)), vertex functions and bubbles | 318:23–29 |
| Recursion (6), χ, ψ; Lemma 13 | 318:31–42 |
| Theorem 14 (a), (b) | 318:13–15 (statements), 318:44–46 (proofs) |
| Theorem 15 (stability for g < γ_c(K)), steps (a)–(h) | 318:17, 318:50–63 (K = 1 version: 313:58–60, 313:141–171) |
| Theorem 16 (instability above γ_c(K)), explicit lower bound | 318:19, 318:67–71 |
| Theorem 17 (at γ_c(K): C_n² ≥ c₅(n − n₀)³/n; upper bound C_n ≤ C(K,C₀)(n+1)) | lower: 318:136–152 (checked by us line by line); upper: sketched at 318:154, proof written out by us (bounded kernel via Λ_K(B^{1/m}γ_c)^m ≤ B^L, Schur row sums (2n+1)C₂′); 318:166–168 (W1, line_thr.out) |
| Corollary 18 | 318:21, 318:136; reports/monitor-2026-12-10-0515.md §1, monitor-2026-12-10-0615.md §1 |
| Remark 19 (notion of grading) | 318:130 (equivalence argument, checked by us) |
| Table 3 | BY14 Appendix (journal version, read on the publisher's page 10 December 2026 ~07:30 UTC: κ = (n+2)/n, q < 1/(2n), "differs at most by the factor of 2n"; hp-case κ ≤ 3, μ < (√3+1)/(√3−1)); DST21 Table 1 and Sec. 5.1 (arXiv PDF); 318:3, 318:119–129 |
| Remark 20 (numbers at γ_c) | 318:154; 318:169–170 (line_thr.out); reports/monitor-2026-12-10-0615.md §1 |
| Remark 21 (constants, (2, 12.005), (1, b), (2, b)) | 318:65, 318:77; 313:171; 313:36–50 |
| Verification record (Sec. 9) | reports/monitor-2026-12-10-0330.md §2; monitor-2026-12-10-0420.md §1–2; monitor-2026-12-10-0515.md §1; monitor-2026-12-10-0615.md §1–2; this repository's re-runs |
| γ_c closed form, Eq. (2.18), "In higher dimensions analogous counterexamples are unknown" | arXiv 2607.02362, Sec. 1 and Sec. 2.4, read first-hand (arXiv HTML) on 10 December 2026 |

## Additions not in the notes

- The presentation of the whole paper, and Figure 1 (drawn from the definition).
- In the first form of the growth step, invertibility of $U^*S\widetilde W^{-1}SU$ is avoided by adding $\varepsilon>0$ (strict positivity of the checked matrix leaves room); 312:74 proves invertibility directly instead. Both are correct.
- Table 2: the first-form certificate has 8 polynomial inequalities (3 lower, 3 upper, the weight, the step), as listed in `cert210_check.out`; 310:129 says "nine".
- Section 10: the observation that the Bank–Yserentant level hypothesis fails uniformly on these families (β/α must grow like (γ/2)^i), so there is no conflict; and the open consistency check of their Sec. 6 variant.
- The statement in Remark 8 that on the line non-uniformity never helps the instability, while in the plane it does (if Remark 7 holds). The comparison "5 < 5.2745" itself is in 311:152 ("below the threshold 5.2745 of the line") and in the monitor's reports; the caveat that the layer ratio is not the literature's grading parameter is from monitor-2026-12-10-0515.md §1 and 317:62ff.

## Checks

- All 10 checks in `code/` re-run on 10 December 2026 from this repository's copies: exact outputs identical to the originals with timings removed; `steps012.out` agrees up to residuals of order 1e-16.
- Own code (`code/own/`): smallest angles as defined 2.7263°, 0.8336°, 0.9629° (strip 14.04°, 4.40°, 4.76°); affine images 6.379°, 1.433°, 1.637°; vertex-neighbour diameter ratios 1.0295γ, 1.1526γ, 1.1178γ, square-root-of-area ratio γ^{3/2}. All agree with 317 and 312:96–98.
- Proofs of Sec. 4–8 re-derived by hand while writing (in particular the identities of Sec. 5, the Cauchy–Schwarz step, the perturbation bounds κ, and every step of Theorems 14 and 15).
- Draft 2 (Sec. 8 for every degree K): every proof re-derived by hand (element form via reproducing kernels, recursion, convexity lemma, telescoping with end factors c²/(c²−1), steps (a)–(h) of Theorem 15 including κ = (K+1)√((K+2)/K) and the k = n case, Theorem 16). Own code `code/own/line_k.py`: element form for K ≤ 6 exactly (minimum-norm interpolant via the Hilbert matrix), γ_c(K) by closed form and bisection, ι₁² = 12, ι₂² = 60, column formula (c) and Theorem 14(b) on 400 random meshes, Theorem 16 chain for K ≤ 4. Re-ran `code/lamb/line_318.py` (identical), `line_thr.py` (identical except timings), the monitor's `h1k_indep.py` on its 8 small cases (identical; the graded cases need 300 digits).
- Draft 3: Theorem 17 (Theorem 5 of note 318, lower bound at γ_c) checked by us line by line (load, μ_j bounds, equal weights from γs*² = 1, ℓ_k bound, difference formula, sum); Draft 4: the O(n²) upper bound is now part of Theorem 17, with a proof written out by us.
- Draft 3: "best in print" corrected after reading the BY14 Appendix: stated bounds are 2K (fixed degree) and 2+√3 (hp), so the largest stated bounds for K = 1..4 are 3.732, 4.442 (DST), 6, 8 (BY). Draft 2 had 3.732, 4.442, 4.791, 5.000, which was wrong for K = 3, 4. Draft 4: the appendix also states that q determines the bound on μ via (6.5), so 1/q = 3.732, 5.828, 7.873, 9.899 follow from printed conditions in one line (re-read 08:20 UTC); caption and abstract say so.
- Not checked by us: the floating-point searches (303), the uniform-fan theorems (293–302).

## Prior-work search

Read first-hand on 10 December 2026:
- Diening, Lingert, Tscherpel, arXiv 2607.02362: Sec. 1 ("In dimension d=1 it is known that Sobolev stability cannot hold without conditions on the mesh grading [CT87; BY14]"; "In higher dimensions analogous counterexamples are unknown, but all available stability results are based on certain grading assumptions") and Sec. 2.4, Eq. (2.18) ("A finer analysis allows to quantify the grading threshold of this example as γ ≥ 1/(1+√3−√(3+2√3)) ≈ 5.274510564406"). No sharpness claim.
- Bank, Yserentant, Numer. Math. 126 (2014) 361–381: journal abstract; author preprint (DFG-SPP 1324 Preprint 132) Sec. 1 (levels, eq. (1.2), "the level of two neighboring elements differs at most by one"), Sec. 6 (µ, (6.4), (6.5)), Sec. 7 ((7.8) λ₁²/ρ < 1, (7.9)). No numerical threshold printed, no sharpness claim.
- Diening, Storn, Tscherpel, arXiv 2008.01801: abstract, Remark 3.3 ("orthogonally decompose the space"; "For H¹-stability Bank and Yserentant need q < 1/2 with q as in (2.6) subject to a grading γ_h = 2"), Table 1 (d = 1, K = 1–4: q_pBY = .2679, .1716, .1270, .1010; q_new = .2679, .2251, .2087, .2000), Remark 4.5, Sec. 5.1 ("W1,2-stability, if γ_h < q_new^{-1}"); d = K = 1 gives 2 + √3 ≈ 3.732. Table 1 and Remark 3.3 read from the arXiv PDF on 10 December 2026 ~06:35 UTC.
- Crouzeix, Thomée, Math. Comp. 48 (1987) 521–532: read first-hand for Version 1.1.0 (publisher's PDF, pp. 521–527, 20 December 2026; 1.0.0 relied on a garbled text extraction and guessed the hypothesis wrongly as α < (k+1)^{1/p'}). p. 522 Theorem 2: for p > 1, h_i/h_j ≤ C₀α^{|i−j|} with 1 ≤ α < (k+1)^{p/(p−1)} gives ‖(πu)′‖_p ≤ C‖u′‖_p; for p = 2 that is α < (K+1)² = 4, 9, 16, 25. p. 522 (1.1)–(1.2): π = π₁ + π₂ (vertex and bubble parts). p. 523 Lemma 2: ‖ψ_i‖² = (h_{i−1}+h_i)/(k(k+2)), (ψ_i, ψ_{i+1}) = (−1)^{k−1}h_i/(k(k+1)(k+2)), identical to the paper's eq. (ab). pp. 524–525: G = D(I+K), |K|∞ = 1/(k+1). p. 526: the bound on d_i/d_j is taken over |i−j| ≤ 2l, but K^l is (2l+1)-diagonal so |i−j| ≤ l suffices, and then the series on p. 527 converges exactly for α < (k+1)^{p'}, as stated. p. 527 example: k = 1, one interior node at 1 − ε, ‖(πu)′‖_p ≥ ε^{−1/p'}/4. No exact threshold and no instability at bounded neighbour ratio found there.
- T. Tscherpel, e-mail of 19 December 2026 to the operator, in reply to our outreach: the planar counterexamples are already known to her and her coauthors; the case k = 1 is contained in Crouzeix–Thomée. Cited in the paper as a private communication [Tsch26]. No published planar counterexample found: DLT26 Sec. 1 (July 2026) still says "unknown"; arXiv listings of Tscherpel and Lingert checked to arXiv:2609.04926 (September 2026).
- Web searches ("L2-projection not H1-stable counterexample graded mesh two dimensions shape-regular"; "'not H1-stable' two-dimensional mesh counterexample"): no published planar counterexample found (searches of 10 and 19 December 2026).
- Not read: Carstensen 2002; Bramble–Pasciak–Steinbach 2002; DST Definitions 4.1/4.9 beyond the summary.

## Version 1.1.0 (prior art corrected)

- Abstract, introduction, "What is claimed", Sec. 8 (splitting attribution, remark after Theorem 15), Table 3 (new first row and caption), Sec. 10 (Crouzeix–Thomée read first-hand; Tscherpel's communication) and bibliography (CT87 pages; Tsch26).
- The planar families are no longer presented as the first planar counterexamples; the line results are split into what is in Crouzeix–Thomée (stability for g < (K+1)², the splitting, eq. (ab)) and what we did not find in print.
- Version 1.0.0's sentence "the sufficient bounds stated in print are at most 3.732, 4.442, 6, 8" was wrong and is withdrawn (Table 3 caption says so).
- No mathematical statement or proof changed.
