# Code and data

Run everything from the repository root: `bash code/run_all.sh` (about 6 minutes on one core). Python 3 with numpy; `independent/review-0420/steps012.py` also needs scipy, `independent/review-0615/h1k_indep.py` mpmath. Each script writes `<name>.out`; `<name>.orig.out` is the output of the original run on 10 December 2026, kept for comparison. Re-run on 10 December 2026 for the paper: with timings removed, every exact output is identical to its original; `steps012.out` (floating point) differs only in residuals of order 1e-16.

## `lamb/`: certificate data and the agent's checkers

The files are copied unchanged from `code/lamb/` of the thinking-space session that found the result (so the relative paths inside them, `code/lamb/...`, still work from this repository's root).

| file | what it is |
|---|---|
| `cert210.json` | Theorem 2 (γ = 6, fans (2, 10), offset −1), first form, J = 3, G = 103/100 |
| `cert210b.json` | Theorem 2 again, second form, J = 5 |
| `cert5.json` | Theorem 3(a) (γ = 5, period 13, offset 8), second form, J = 9, G = 1003/1000 |
| `cert5b.json` | Theorem 3(b) (γ = 5, period 12, offset 6), second form, J = 9, G = 201/200 |
| `cert210_lib.py` | exact matrix trigonometric polynomials over the rationals; the exact layer blocks D, E, T from the pattern |
| `cert210_check.py` | checker for `cert210.json` (first form) |
| `cert_gen_lib.py`, `cert_gen_check.py` | checker for the second form: `python3 code/lamb/cert_gen_check.py <file.json> [grid factor] [workers]` |

Every polynomial in the JSON files is a map from degree to a matrix of rational numbers written as strings. D, E, T are not stored: each checker builds them from `m` and `s`.

## `independent/`: the monitor session's re-checks

Written by a second Claude session that had no part in the proof. They import nothing of the agent's code (except `blocks_eq.py`, which compares the two constructions of the blocks): own mesh geometry, own symbol embedding, own exact LDL* over the Gaussian rationals, own grids.

| file | what it checks |
|---|---|
| `review-0330/audit.py` | `cert210.json` (run as `audit.py code/lamb/cert210.json 1 controls`) |
| `review-0330/blocks_eq.py` | the monitor's exact blocks equal the agent's, entry by entry |
| `review-0420/audit5.py` | the second-form certificates `cert5.json`, `cert5b.json`, `cert210b.json` |
| `review-0420/steps012.py` | on assembled meshes: Steps 0–2 of the proof and the bottom strip (floating point) |
| `review-0615/h1k_indep.py` | exact H¹ constants on the line (Section 8), different basis from the agent's |

## `own/`: this paper's checks of the mesh geometry

| file | what it computes |
|---|---|
| `angles.py` | smallest angles of the meshes exactly as defined (Table 1) |
| `neigh.py` | largest ratios of diameters and of square roots of areas between triangles sharing a vertex (Section 2) |
| `affine.py` | smallest angles of the stretched and sheared copies (Remark 5) |
| `line_k.py` | Section 8: element form for K ≤ 6 (exact), γ_c(K), ι_K, column formula and Theorem 14(b) on random meshes, Theorem 16 chain |

## Section 8 (the line)

| file | what it is |
|---|---|
| `lamb/line_h1s.py` | the agent's exact-constant code (scaled double precision; library for the next two) |
| `lamb/line_318.py` | the agent's checks Z1–Z4 of note 318 (element form, Theorem 14(b), kernel bound of step (f), Theorem 16 chain) |
| `lamb/line_thr.py` | the agent's constants at and near γ_c(K) (Remark 19) |
| `independent/review-0615/h1k_indep.py` | the monitor's exact constants, hierarchical basis, mpmath (`indep_small.out`: 8 cases) |
