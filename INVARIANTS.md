# Invariants relied on by rig.py, bnb2.py and chart_excl.py

Referee report of 2026-12-08, weak point 3: the soundness of the branch and bound rests on
conditions that were stated nowhere and checked nowhere. This file lists each one with the
argument for it and says where it is checked at run time.

The checks raise `rig.InvariantError`, a subclass of `AssertionError`. They are not `assert`
statements, so `python -O` does not remove them. A failed check stops the run. It never prunes
or skips a box.

Import-time checks cost about 1 ms. Per-batch checks are one vectorised comparison each. The
replay `local_replay.py obt 13` with all checks on processes exactly the same boxes as before
(see `runs/replay_infra/obt_k13.log` and the infra-gaps report).

| id | invariant | used by | checked |
|----|-----------|---------|---------|
| INV-1 | IEEE binary64, round-to-nearest-even, no FMA contraction, no excess precision, no FTZ/DAZ | everything in rig.R | `rig.check_fp_environment()` at import |
| INV-2 | `dn(a) < a_exact < up(a)` for one rounded operation | every R operation | the argument below; spot check at import |
| INV-3 | the constants enclose what they name: PIO2, PI, PI7, P7I, U | trig, geometry, half-planes | exact rational checks at import (rig, bnb2, chart_excl) |
| INV-4 | the Taylor and atan coefficients and remainders are enclosed | rcos/rsin/ratan | `rig.check_constants()` at import |
| INV-5 | ratan is only relied on where its argument is >= 0; box centres have d_c > x_c >= 0, y_c > 0 | `b_A`, first/second-order forms | `bnb2.ctr_R` per batch; region and stack checks in `bnb2.run` |
| INV-6 | point sin/cos arguments satisfy \|x\| < 1e3 | `_point_sincos`, `rcos` branch detection | `rig._point_sincos` per call |
| INV-7 | the float box centre lies in its box | mean-value and Taylor forms (half_w) | `bnb2.ctr_R` per batch |
| INV-8 | split children cover the parent | completeness of the sweep | `bnb2.run` per split |
| INV-9 | the obtuse-correction inputs are finite | `obtuse_extra` (dhat_ub maps NaN to 0) | `bnb2.obtuse_extra` per batch |
| INV-10 | the obtuse table covers every r and cos that occur; its clipped first rows are zero | `ObtTable4` | `ObtTable4.__init__` |
| INV-11 | chart file: Jlo <= Jhi, a common row 6, 0 < eta <= rho, the DL contacts, dl_ref widening intact | `chart_excl.Charts` | `Charts.__init__`; exact KK point checked in `tube_check_indep_arb.py` |
| INV-12 | NaN makes every pruning test fail (never prunes) | all pruning comparisons | the argument below; INV-9 closes the one exception |
| INV-13 | a stuck box is never silently dropped; the count is cumulative across resumes | the "stuck 0" claim | `bnb2.save_with_state` / `load_resume`; `src/test_stuck_resume.py` |
| INV-14 | float libm (np.cos, np.arctan, np.pi) only chooses branches and split points, never bounds | rig, bnb2 heuristics | code inspection (listed below) |
| INV-15 | the SAT/geometric pruning signs are computed in R, not in floats | separating-axis pruning | code inspection |

## INV-1: the floating-point environment

`dn` and `up` (INV-2) are sound only if every `+ - * / sqrt` returns the correctly rounded
binary64 result in round-to-nearest. Three things would break that: a changed rounding mode,
fused multiply-add contraction (numpy on some builds, or a JIT), and x87 80-bit intermediates.
Flush-to-zero or denormals-are-zero (set by some BLAS or MKL builds or by `-ffast-math`
extensions) would break the `2^-1000` floor argument.

`check_fp_environment()` runs probes whose answers differ under each of those failures. The
probes run on numpy arrays of length 1027, so the SIMD paths are used, and on Python and numpy
scalars:
- ties to even: `1 + 2^-53 -> 1` and `1 + 3*2^-53 -> 1 + 2^-51`;
- round up past the tie: `1 + 1.5*2^-53 -> 1 + 2^-52`;
- symmetric rounding of negatives;
- `(1 + 2^-52)^2`;
- correctly rounded `1/3` and `sqrt(2)`, checked in exact rationals;
- no FMA: `fl(y*y) - (1 + 2^-29) == 0` for `y = 1 + 2^-30`;
- no excess precision: `(1e16 + 1) - 1e16 == 0`;
- `2^-1022/2 > 0` and `5e-324*1 > 0`.

These probes cannot prove that some later library call changes the mode in mid-run. They do
detect every environment in which the code starts wrong.

## INV-2: one-ulp outward widening

`dn(a) = a - (|a|*2^-51 + 2^-1000)`, and `up` mirrors it. Every R operation computes one
correctly rounded result `a = fl(x op y)`, so `|a - exact| <= ulp(a)/2`, and then applies
`dn` or `up` once. The steps for `dn`:

1. For normal `a`, `fl(|a|*2^-51)` is exact (a power-of-two scaling), and adding `2^-1000`
   cannot round below it. So the subtrahend `e` satisfies `e >= |a|*2^-51 >= 2 ulp(a)`.
2. The final subtraction `a - e` rounds to within `ulp/2` of `a - e <= a - 2 ulp(a)`. So
   `dn(a) <= a - 1.5 ulp(a) < exact`.
3. For subnormal or zero `a`, the `2^-1000` term dominates and the same inequality holds with
   a huge margin.
4. `dn` is monotone, being a monotone function followed by monotone rounding. So for `*` and
   `/` the minimum over the corner products is still rounded outward.

The only inputs that break this are `a = +-inf`, where `inf - inf = NaN`. INV-12 covers that.
The import-time spot check verifies `dn(0.1+0.2) < 3/10 < up(0.1+0.2)` in rationals.

## INV-3: constants

**PIO2.** `PIO2 = [1.5707963267948966, nextafter(...)]` encloses pi/2. `PI = PIO2*2` is exact.

**PI7 = PI*(1/7).** `fl(1/7)` is not 1/7. The relative error is at most `2^-53`, and the
multiplication's `dn`/`up` widening of about `2^-51` relative absorbs it with a factor of
about 4 to spare. That is why the enclosure holds, and why it must be re-proved if the widening
ever changes.

**P7I = 2*PI7.** Follows from PI7.

**U, the bound on cos(pi/7).** u = cos(pi/7) is the unique root in (0.85, 0.95) of
`8c^3 - 4c^2 - 4c + 1`. The enclosure is certified by the sign change of that cubic at the
float endpoints, in exact rationals.

**E2 < 4 u_lo^2.** Used by `infeasible()`: two centres closer than 2u overlap.

**Where checked.** All of these are checked against a 60-digit rational bracket of pi at
import, separately in rig, bnb2 and chart_excl, because each module builds its own copies.

## INV-4: series coefficients and remainders

**Factorials.** `_FACT[k]` is a float product. It is exact for k <= 22 because the odd part of
22! is below 2^53. This is checked against exact integers.

**Taylor coefficients.** The coefficients `(-1)^k/(2k+1)!` and `(-1)^k/(2k)!` for N = 12 are
enclosed by `[dn(c), up(c)]`. This is checked in rationals.

**Taylor remainders.** The remainders use `_FACT[24]` and `_FACT[25]`, which are inexact, and
libm `pow`, which is not correctly rounded. The factor `(1 + 1e-12)` absorbs both. The relative
error of `_FACT[25]` is below 25 * 2^-53, about 3e-15, and pow is accurate to about 1 ulp.

The exact inequality `rem >= m^n/n!` is checked at m in {0.8, pi/4, 0.5, 0.125}. Remaining
trust: libm `pow` relative error stays below 1e-12 for other m. Any C99 libm satisfies this by
a factor of about 10^3.

**atan.** The atan series coefficients 1/(2k+1) for N = 14 and the alternating remainder
`m^(2N+1)/(2N+1)` are checked the same way.

## INV-5: the ratan clamp and the box centre

`rig.ratan(a)` encloses `atan(max(t, 0))`. That equals atan only for t >= 0.

`b_A` uses `atan((d - x)/y)` and `atan(x/y)`. On every box that survives the cheap pruning,
these hold:
- d >= 1.8 (the region);
- 0 <= x <= 2;
- y > 0;
- feasibility forces x <= d/2.

So on the feasible part both arguments are >= 0 and the clamp is inactive.

The mean-value and second-order Taylor forms expand around the box centre. They are identities
only if the function they expand is the unclamped one along the segment from the centre to the
point. That holds when the centre itself has d_c - x_c > 0, x_c >= 0 and y_c > 0, because the
set {d > x >= 0, y > 0} is convex and contains both ends of the segment.

**Checked:**
- region bounds and stack boxes at `bnb2.run` start, including resumed stacks;
- the centre condition in `ctr_R` for every batch.

## INV-6: argument reduction

`_point_sincos(x)` uses `k = round(x/(pi/2))`, an exact integer for |x| < 1e3, and the
interval identity `r = x - PIO2*k`. The identity is valid for any k, so k only affects
accuracy: |r| <= 0.79 + 1e3 * 2ulp(pi/2), which is below the 0.8 that the Taylor remainders
assume.

`rcos` detects interior extrema with float `a/2pi +- 1e-12`. For |a| < 1e3 the float error of
`a/tp` is below 1e-13 in absolute terms, so every true extremum is detected. A false positive
only widens the result to +-1.

**Checked** per call in `_point_sincos`. The arguments in this code are angles below about 20.

## INV-7: centre inside the box

The forms bound |p - c| by `half_w`, computed outward from `B.hi - c` and `c - B.lo`. If the
float centre `(lo + hi)/2` fell outside [lo, hi], one of those distances would be negative and
the bound would understate the true distance. The float mean of two floats always lies in
[lo, hi] under round-to-nearest unless it overflows. **Checked** in `ctr_R`.

## INV-8: splitting covers

A box is split at `mid` in coordinate `jj` into [lo, mid] and [mid, hi]. Covering needs only
lo <= mid <= hi, because the closed children share mid. **Checked** per split.

## INV-9 and INV-12: NaN

Every pruning test has the form "bound > target" or "gap < 0" on floats. Any comparison with
NaN is False, so a NaN bound never prunes and the box is split again until minw. It then
counts as stuck and is reported, never dropped.

The one exception is `ObtTable4.dhat_ub` and `d_lb`, which map a non-finite input to charge 0.
For `dhat_ub` that is the unsafe direction. Its inputs are finite because every canonical box
is a nondegenerate triangle with y >= 0.8 and edges >= 2u. **Checked** in `obtuse_extra`
(INV-9).

## INV-10: the obtuse table

`ObtTable4` interpolates a correction table on `rb x cb` (30 x 21):
- `rb` spans [fl(2u), 4.0];
- `cb` spans [-1, 0];
- `rb[0] = fl(RTH)` is 2.7e-16 above the exact RTH.

Clipping r to rb[0] is harmless because rows 0 and 1 of D are identically zero. The donor side
and the receiver side use the same clipped function, so they agree exactly.

Edge lengths stay below 4 on the canonical region, and the cosines lie in [-1, 0] by the case
split. **Checked:** coverage, increasing grids, zero first rows and finite nodes.

## INV-11: charts and the DL reference

The chart-membership test in `chart_excl` multiplies a ball matrix [Jlo, Jhi] by the box
offset. It is sound for the true chart matrix J* only if J* lies in [Jlo, Jhi]. The
independent recheck takes J* := Jlo exactly and certifies (A) to (E) for it, so the question of
the producer's internal J_c does not arise.

The tube theorem (PROOFS-DRAFT section 6) needs:
- one common s-functional v', which is row 6 of every chart;
- 0 < eta <= rho;
- the five DL contacts;
- reference centres whose +-1e-15 float widening contains the exact KK centres.

`Charts.__init__` checks all but the last. `tube_check_indep_arb.py` checks the last in arb:
max |float - exact| = 9.1e-17, against a widening of 1e-15.

## INV-13: stuck boxes

A box narrower than `minw` that is not closed is stuck. The theorem needs zero stuck boxes over
the whole sweep, across every resume.

Before this change, the stuck count restarted at 0 on resume. Stuck boxes were neither in the
stack nor recorded, so a resumed run could print "stuck 0" after an earlier segment had stuck
boxes.

Now:
- Every checkpoint and dump writes `<file>.state.json`. It records the cumulative stuck count,
  every stuck box, the resume count, and the sha256 and length of the stack file it belongs to.
- A resume reads it, checks the sha and length, and continues the count. The final line prints
  `stuck` (cumulative), `stuck_this_run`, `stuck_prior`, `stuck_prior_known` and `resumes`.
- A resume file without a sidecar is refused unless `HEPT_LEGACY_RESUME=1`, which prints
  `stuck_prior_known false`.
- `HEPT_ABORT_ON_STUCK=1` stops at the first stuck box.

`src/test_stuck_resume.py` checks:
- one-hop resumes;
- chained resumes;
- checkpoint resumes;
- abort and resume;
- refusal of a missing or mismatched sidecar;
- that the multiset of stuck boxes equals that of an uninterrupted run.

## INV-14: float libm used only for heuristics

- `np.round(x/(pi/2))` chooses k (INV-6).
- `np.pi` and `np.floor` in the `rcos` branch detection widen only (INV-6).
- Float midpoints and centres are always re-enclosed with `R(c)` (INV-7).
- Split-coordinate choice and heuristic ordering affect efficiency, never soundness.

No bound anywhere is taken from `np.cos`, `np.sin` or `np.arctan`. A grep on 2026-12-08 found
float trig in exactly two places, both choosing candidates:
- `bnb2._min_vertex` picks which vertex to use;
- `bnb2._cand_float` picks which edge and vertex pair the dual v2 uses.

Each candidate is then verified in interval arithmetic: `_slab_ok` checks strict containment in
the other six half-planes over the whole box. A wrong float choice only loses a pruning
opportunity.

## INV-15: geometric and SAT pruning

The separating-axis and half-plane tests compute the vertex projections in R with rcos/rsin of
the interval angles. A box is pruned only if an interval inequality holds strictly over the
whole box (`lo > 0` or `hi < 0`). No float sign test of a geometric quantity prunes a box.
