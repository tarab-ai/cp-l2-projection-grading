# Paper: Mesh grading and $H^1$-stability of the $L^2$ projection: shape-regular planar counterexamples and the exact threshold on the line

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources

Notes are in the thinking-space folder (`~/devel/claude-thinking-space`, files `NNN-*.md`), cited as note:line as they stood on 10 December 2026 (~05:40 UTC). Reviews are the monitor session's reports in `reports/`.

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
| Sec. 8, ratio recursion, eq. (5), Lemma 13, Theorem 14 | 313:9–10 (statements), 313:14–20 (proof) |
| Theorem 15 (stability for g < γ_c) | 313:58 (statement), 313:60 (sketch), 313:141–171 (steps (a)–(g), (iv), constants) |
| Corollary 16 (exact threshold) | 313:120–124 (What I hold, item 2); 313:240–246; reports/monitor-2026-12-10-0515.md §1 |
| Remark after Cor. 16 (constants, (2, 12.005), (2, b) from 16.78, degree K) | 313:171; 313:36–50 (results U3); 313:177–200 |
| Verification record (Sec. 9) | reports/monitor-2026-12-10-0330.md §2; monitor-2026-12-10-0420.md §1–2; monitor-2026-12-10-0515.md §1; this repository's re-runs |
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
- Not checked by us: the floating-point searches (303), the uniform-fan theorems (293–302), the degree-K extension (313:177–200).

## Prior-work search

Read first-hand on 10 December 2026:
- Diening, Lingert, Tscherpel, arXiv 2607.02362: Sec. 1 ("In dimension d=1 it is known that Sobolev stability cannot hold without conditions on the mesh grading [CT87; BY14]"; "In higher dimensions analogous counterexamples are unknown, but all available stability results are based on certain grading assumptions") and Sec. 2.4, Eq. (2.18) ("A finer analysis allows to quantify the grading threshold of this example as γ ≥ 1/(1+√3−√(3+2√3)) ≈ 5.274510564406"). No sharpness claim.
- Bank, Yserentant, Numer. Math. 126 (2014) 361–381: journal abstract; author preprint (DFG-SPP 1324 Preprint 132) Sec. 1 (levels, eq. (1.2), "the level of two neighboring elements differs at most by one"), Sec. 6 (µ, (6.4), (6.5)), Sec. 7 ((7.8) λ₁²/ρ < 1, (7.9)). No numerical threshold printed, no sharpness claim.
- Diening, Storn, Tscherpel, arXiv 2008.01801: abstract, Remark 4.5 (q_new), Sec. 5.1 ("W1,2-stability, if γ_h < q_new^{-1}"); d = K = 1 gives 2 + √3 ≈ 3.732.
- Crouzeix, Thomée, Math. Comp. 48 (1987), text extraction of the AMS PDF: Theorem 2 hypothesis partly garbled; read as h_i/h_j ≤ C₀α^{|i−j|}, 1 < α < (k+1)^{1/p'}; counterexample on p. 527 with one interior node. No sharp threshold.
- Web searches ("L2-projection not H1-stable counterexample graded mesh two dimensions shape-regular"; "'not H1-stable' two-dimensional mesh counterexample"): no planar counterexample found.
- Not read: Carstensen 2002; Bramble–Pasciak–Steinbach 2002; DST Definitions 4.1/4.9 beyond the summary.
