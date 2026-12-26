# PREREG: heptagon v1.2 patched tube checkers (written 2026-12-25, before any rerun)

Model: claude-opus-5-5. Release tree read only (<repo>, HEAD ee54a74; paths normalised in v1.2, see CHANGES-v1.2.md).
No sweep replay was run or touched.

## What is patched (Chen AUDIT.md qualification (3))
- `tube_glue_arb.py`: infnorm_vec, infnorm_mat -> max of exact upper endpoints (`abs(x).upper()`, `s.upper()`).
- `tube_recheck_arb.py`: rowmax and the (G) vector norm -> exact upper endpoints; (E') reach ->
  `eta + max(arb(off), d.upper())`; Lemma 6.0 rule: chart matrix J* := Jlo exactly, the 2-ulp bound
  D <= 2 ulp(J') replaced by D := max_ij (up2(Jhi_ij) - dn2(Jlo_ij)) (exact arb, upper endpoint),
  which bounds |J - J*| for every J in the producer's ball (the producer exports Jlo/Jhi as
  round-to-nearest of its ball endpoints, error <= 1/2 ulp, inside the 2-ulp widening);
  ||J*^{-1}|| computed from Jlo, not from the midpoint matrix.
- `tube_check_indep_arb.py` (v1.1): HP, Q, Wm, B2, off, (G) norm and vector max -> exact
  upper/lower endpoints (no float keys, no float() rounding in certified predicates).
- Producer `local_tube_arb.py` is NOT patched: its float max/min of round-to-nearest endpoints is
  covered by the recheck's 2-ulp widening (rounding is monotone, so max of rounded = rounded max).
- Only report-only lines are added (absolute minimum slacks); no predicate is loosened.

## Inputs and runs (as the release runs them, from the release root)
- `python src/tube_glue_arb.py runs/charts_w030c.json`
- `python src/tube_recheck_arb.py runs/charts_w030c.json`
- `python src/tube_check_indep_arb.py runs/charts_w030c.json runs/f_w030.npy --delta 5e-10` and `--delta 0`
  (as `runs/tube_indep.sh`). Inputs read in place from the release runs/ (sha256 recorded).
  Original (unpatched) copies run too, to reproduce the logged old margins.

## Bar
Every patched check passes (glue: G, Ov; recheck: A-D, K', E', G, Ov, W; indep at delta 5e-10:
A-E, G, W, Ov) with its margin (minimum slack) reported next to the old margin. The indep run at
delta 0 is expected to FAIL (E) on ~39 charts as in v1.1; that is a known property, not part of the bar.
If (E)/(E') no longer certifies after the fix, that is reported plainly as a failure of the bar.

## Must-fail controls (each patched checker must reject a tampered input)
- C1 glue: one chart's rho reduced so that (G) lhs/rho for its outgoing pair exceeds 1
  (rho_c set to 0.85 x its value, below the 0.8744 worst ratio for at least the worst pair; we
  tamper the worst pair's source chart).
- C2 recheck: (E') tampered: off of chart 992 raised past its margin (off += 2 x (1-q) rho margin, i.e.
  off set so that eta + off > (1-q+) rho (1+5e-10)); and separately (K') tampered: one Jhi entry
  widened by 1e-3 so D blows d past rho*5e-10. Each must print FAIL and exit 1.
- C3 indep: chart 992's eta raised by 2 x its E margin (eta + 5.1e-14); the tampered file keeps all
  charts (--limit takes a prefix; --limit 993 is used to bound time) and the run must report
  NOT CERTIFIED with (E) at chart 992. Also a (G) tamper: chart 1's rho scaled by 0.5 in the indep
  input with --limit 3 must fail (G) (or (E), which also depends on rho; either rejection counts,
  the reported condition is recorded).
- C4 (selection-specific, unit level): overlapping arb balls a = [1 +/- 1e-6], b = [1 +/- 1e-3] in
  that order. The old `max(abs(x) for x in [a, b])` keeps a (b > a is not certain), upper 1.000001,
  which is NOT an upper bound for b (upper 1.001). Must-fail: a check "max < 1.0005" passes under the
  old rule and must fail under the new rule (`max(abs(x).upper() ...)` = 1.001).

## Stop rule
Stop and report (no further patching) if: any unpatched rerun does not reproduce its logged
margins; any patched check fails on the release input; any control is accepted; or any single run
exceeds 30 min (then report its size for cloud). Timebox 2 h.
