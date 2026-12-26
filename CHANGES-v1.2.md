# CHANGES in v1.2 (December 2026)

Source: Bo Chen, independent audit of release v1.0.1 (github.com/bochencs/pc854-regular-heptagon-packing-proof,
AUDIT.md, commit 837761b, 15 December 2026). AUDIT.md lines 11-14 list three qualifications: "the old region
descriptions are not the executed regions; the exported summaries are not standalone certificates; and a
maximum selected by comparing overlapping balls need not be an upper bound."

## Unchanged

The theorem, the constant delta_DL = 0.892690686126508..., the chart file `runs/charts_w030c.json`
(sha256 3237cf54...), the sweep code (`rig.py`, `bnb2.py`, `chart_excl.py`) and all box counts are unchanged.
No sweep is rerun: the sweep never used the defective selection (Chen AUDIT.md 493-521 agrees). Every margin
below exceeds the possible selection error by at least 3 orders of magnitude (smallest: (E') slack 2.9e-14 against d <= 3.3e-18 and ulp-level selection error), so no conclusion changes.

## (3) Maxima over overlapping balls (code fix)

**Defect.** Several certification checkers took a maximum over arb balls with Python `max`, either by
ball comparison (`max(abs(x) for x in v)`, which keeps the earlier ball when two balls overlap) or by a float
key (`key=lambda x: float(x.upper())`, round-to-nearest), and used the selected ball as an upper bound.
Neither is an upper bound in general: the first can be short by one ball diameter, the second by 1 ulp.
Lemma 6.0 of PROOFS-DRAFT also bounded |J - J'| by 2 ulp of the exported entry, which does not bound the
ball width of an entry near zero.

**Fix.** Every maximum used as an upper bound is now the maximum of the balls' exact upper endpoints
(`x.upper()` in python-flint is an exact zero-radius arb, so `max` over them is exact); every minimum used as
a lower bound is the minimum of exact lower endpoints. In Lemma 6.0 the chart matrix is J* := Jlo exactly and
|J - J*| is bounded by D := max (up2(Jhi) - dn2(Jlo)), not by 2 ulp. Files (diff: `runs/v1.2/PATCH.diff`):

| file | sites (v1.1 line) | change |
|---|---|---|
| `src/tube_glue_arb.py` | 31 `infnorm_vec`, 32-37 `infnorm_mat` (33-36 were dead code, removed) | `max(abs(x).upper() ...)`, `max(row_sum.upper() ...)` |
| `src/tube_recheck_arb.py` | 35-42 `Jball` (2-ulp D at 41), 43-47 `Jmid`, 48-49 `rowmax`, 63 d, 65 reach, 81 (G) | D := max(up2(Jhi) - dn2(Jlo)).upper(); J* := Jlo (for ||J*^-1||); exact-upper rowmax; reach = eta + max(off+, d.upper()); (G) vector norm by exact uppers |
| `src/tube_check_indep_arb.py` | 294 (A) HP, 303 (B) Q, 307 (C) Wm, 312 (D) B2, 314 off, 353-354 (G) | exact upper/lower endpoints; (A) is now decided on the exact arb maximum instead of its float rounding |
| `src/local_tube_arb.py` (producer) | 102-133 | not changed: it exports round-to-nearest floats of exact endpoints (error <= 1/2 ulp); the recheck widens every export by 2 ulp and the certificate recomputes everything, so the producer's output is only a proposal |

Report-only lines (absolute minimum slacks) were added to the three checkers; no predicate was loosened.

**Rerun (2026-12-25, python-flint 0.9.0, numpy 2.5.4, CPython 3.14, Windows; inputs read from the release
`runs/`, sha256 in `runs/v1.2/inputs.sha256`; all v1.2 logs, controls and the driver `runs/v1.2/hept_v12_run.sh` are in `runs/v1.2/`).** Old = v1.0.1/v1.1 logs (reproduced by rerunning the unpatched
copies `runs/v1.2/orig/*.py`, identical to the v1.1 sources: `runs/v1.2/orig_*.log`).

| checker / check | old (v1.0.1 / v1.1 log; reproduced) | v1.2 patched | verdict |
|---|---|---|---|
| tube_glue (G), 1529 pairs | worst lhs/rho 0.8744 | worst lhs/rho 0.8744; min slack rho_c - lhs = 7.534737e-6 | CERTIFIED |
| tube_glue (Ov) | worst gap -6.388e-5 | -6.388e-5 | CERTIFIED |
| tube_recheck (E'), 1530 charts | worst ratio 0.999999999500 | worst ratio 0.999999999500; min slack 2.903551e-14 | CERTIFIED |
| tube_recheck (K') | passed (no margin logged) | min slack 2.999674e-14; max d = 3.264e-18 (D now the exported interval width, not 2 ulp) | CERTIFIED |
| tube_recheck (G) / (Ov) / (W) | 0.8744 / -6.388e-5 / 0.9000 | 0.8744 (slack 7.534737e-6) / -6.388e-5 / 0.9000 | CERTIFIED |
| tube_recheck (A)-(D) | pass | pass (unchanged code) | CERTIFIED |
| tube_check_indep, delta 5e-10: (A) | -0.15926925659 | -0.15926925659 | CERTIFIED |
| (B) max q | 0.0320471882571 | 0.0320471882571 | CERTIFIED |
| (C) min w | 0.0193554139114 | 0.0193554139114 | CERTIFIED |
| (D) min beta2 | 0.0622915697892 | 0.0622915697892 | CERTIFIED |
| (E) max ratio / min margin | 0.999999999567 / 2.52186591759e-14 (chart 992) | 0.999999999567 / 2.52186591759e-14 (chart 992) | CERTIFIED |
| (G) / (W) / (Ov) | 0.874421 / 0.900000 / -6.3885e-5 | 0.874421 (slack 7.534737e-6) / 0.900000 / -6.3885e-5 | CERTIFIED |
| tube_check_indep, delta 0 (not part of the claim) | (E) fails on 39 charts, worst ratio 1.00000000006 | (E) fails on 39 charts, worst ratio 1.00000000006, margin -3.49e-15 (chart 1256); all other conditions pass | NOT CERTIFIED, as in v1.1 |

All printed margins are unchanged to the printed digits: in the release data no overlapping-ball or float-key
selection changed the result. (E) at delta 5e-10 still certifies after the fix with margin 2.52e-14. In
`tube_check_indep_arb.py` that margin does not use the 2-ulp rule: the chart matrix there was already
J* = Jlo (since v1.1), and delta = 5e-10 only enlarges the cube on which (A)-(E) are certified directly. The
excluded set {|J*(z - z_c)| <= rho} lies inside that cube. Run times: glue and recheck 1-3 s each, indep about 5 min.

**Must-fail controls (preregistered in `runs/v1.2/PREREG.md`; control scripts in `runs/v1.2/controls/`).**

| control | tamper | result |
|---|---|---|
| C1 glue | every rho x 0.85 (below the 0.8744 worst ratio) | NOT CERTIFIED, 1529/1529 pairs fail (G), worst 1.0287 (the glue script prints the verdict but always exits 0, as in v1.0.1) |
| C2a recheck | chart 992 off raised by 2x its (E') slack | FAIL E' at chart 992, ratio 1.000000000517, exit 1 |
| C2b recheck | chart 5 Jhi[0][0] += 1e-3 | FAIL K' and E' at chart 5 (d = 4.6e-6), exit 1 (the old 2-ulp rule ignored the interval width and would not see this tamper) |
| C3a indep | chart 992 eta + 2 x 2.52e-14 | FAIL (E) at chart 992, margin -2.52e-14, exit 1 |
| C3b indep | chart 0 rho x 0.5 (--limit 3) | FAIL (E) chart 0 and (G) pair 0->1, exit 1 |
| C4 selection | balls [1 +/- 1e-6], [1 +/- 1e-3] | the old ball-compare max returns upper 1.000001 and accepts "< 1.0005"; the v1.2 max returns 1.001 and rejects it |

All the controls were rejected as preregistered.

## (1) Region text and the 2√3 display

The executed sweep regions (`src/modal_sweep.py:31-44`, `src/local_replay.py:4-19`: d from 1.8019377358048,
all three angles from -1e-12 to fl(2pi/7) + 1e-12 = 0.8975979010266552) contain the regions the v1.0.1 text
described; the text was already corrected in v1.1 (CHANGES-v1.1 rows 1, 3, 4). Remaining in v1.2:
PROOFS-DRAFT.md:214 `y <= d sqrt3/2 <= 3.4641 < 3.5` -> `y <= d sqrt3/2 <= 2√3 < 3.4642 < 3.5`
(3.4641 is below 2√3 = 3.46410161..., so it was not a valid upper rounding; the executed y range reaches 3.5,
so coverage is unaffected).

## (2) What is a certificate

The exported files are summaries, not standalone certificates. `runs/charts_w030c.json` stores
round-to-nearest floats (q, off, hp, w_min, B2, excess_lower, beta values) and the sweep logs store node and
box counts; none of these can be checked on its own. What certifies the tube is a checker run on inputs:
`src/tube_check_indep_arb.py` (v1.2) recomputes (A)-(E), (G), (W), (Ov) in arb from z_c, J* = Jlo and the f
coefficients `runs/f_w030.npy` only (with `runs/dl_ref.json` for the reference point), without importing
the producing code. `src/tube_recheck_arb.py` and `src/tube_glue_arb.py` re-check the exported summary
values; they are kept as consistency checks and are no longer cited as the certificate (PROOFS-DRAFT 6.0,
6a and section 7 are edited accordingly; applied in v1.2). The sweep itself writes no per-box
certificate (as already stated in README and CHANGES-v1.1); its evidence is the code plus the inputs plus a
replay.

## Independent audit

An independent computational check of release v1.0.1 was made by Bo Chen (github.com/bochencs/pc854-regular-heptagon-packing-proof, AUDIT.md, commit 837761b, 15 December 2026). It re-certified the 1,530 charts and 1,529 gluing links with Arb and closed all 99 sweep roots with an independently written, outward-rounded C++ interval branch-and-bound (57,746,163 nodes, none open). This is computational confirmation that reuses our reduction. It is not a human referee report and not a formal verification.

## Path normalisation

As in v1.1 (CHANGES-v1.1.md, "Path normalisation"), machine-specific absolute paths in `runs/v1.2/` were
replaced: the repo root by `<repo>/`, the temporary folder by `<tmp>/`, the per-user Python site-packages by
`<home>/site-packages/`. The reruns were made from a staging folder outside the repo; its `src/`, `orig/`,
`controls/` and `runs/` are written as `<repo>/src/`, `<repo>/runs/v1.2/orig/`, `<repo>/runs/v1.2/controls/`
and `<repo>/runs/v1.2/` (the staging `src/` files are byte-identical to the committed ones). Each touched log
starts with `# paths normalised in v1.2: see CHANGES-v1.2.md`. Only path strings changed; no hash, count or
margin. In `runs/v1.2/PREREG.md` an internal file name and an internal decision id were replaced by plain
wording; nothing about the plan, bar or controls was changed.
