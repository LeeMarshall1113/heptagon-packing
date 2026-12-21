# CHANGES in v1.1 (erratum draft, staged locally, not released)

Sources: second hostile referee report (Fable, 2026-12-13, against HEAD 31db7e9) and the first referee report (2026-12-08, five weak points).

## Unchanged

The theorem, the constant delta_DL = 0.892690686126508..., and all box counts (main 91,520,252; obtuse 34,047,698; total 125,567,950) are unchanged. No mathematics, constant or count was edited. All edits below are text corrections to match the logs.

## Documentation fixes in this release

| # | File (v1.0 line) | Fix | Referee item |
|---|---|---|---|
| 1 | README.md:52 | Replay region t1,t2 upper bound 0.8975979010256552 -> 0.8975979010266552 (fl(2pi/7)+1e-12), as in the argv line of `runs/replay_a1/obt_k13.log`. With the old value a reader does not replay the logged run (the referee's replay of the old region used 1,070,345 boxes, not 1,066,185; verdict still done, stuck 0, open 0). | Fable issue 5 |
| 2 | README.md:39 | "Six slices that resumed" -> "Seven" (main 2, 5, 39f, 39g; obtuse 7, 26, 44). The seven logs containing a resume are runs/sweep_main_a1/{k2,k5,k39f,k39g}.log and runs/sweep_obt_a1/{k7,k26,k44}.log. | Fable issue 6 |
| 3 | PROOFS-DRAFT.md:173-176 | Sweep regions updated to the logged ones: d lower end 1.8019377358048 (not ...8383); t_0 contiguous from -1e-12 to 0.8975979010266552 over 54 main jobs / 45 obtuse slices; t_1, t_2 in [-1e-12, 0.8975979010266552]. | Fable issue 6 |
| 4 | PROOFS-DRAFT.md:366-369 (Lemma 2.1(c)) | Disc lies in W_{L+12.5} (q is only known to lie in W_{L+8}), still inside W_{L+20}; was W_{L+4+4.5}. | Fable issue 6 |
| 5 | PROOFS-DRAFT.md (Lemma 1.1, before the canonical-form list, ~line 200) | One sentence on ties: several canonical forms may exist; the sweep covers all and boxes are pruned only when certainly excluded, so ties are harmless. | Fable issue 6 / question 1 |
| 6 | README.md:11 | One sentence: the upper bound is self-contained, uses no hypothesis of the Kallus-Kusner local theorem; from Kuperberg-Kuperberg it uses only the existence of a packing of density delta_DL and the reference triangle coordinates. | Fable issue 8 |

## Infrastructure fixes inherited from branch infra-gaps (commits 857703a, 552240a)

These address first-referee weak points 2-4. Note that they change the sha256 of `rig.py`, `bnb2.py` and `chart_excl.py`: the published a1 logs certify the v1.0 files, not these.

- #2 Tube provenance: `local_tube_arb.py` writes a PROVENANCE block (sha256 of code and data inputs, argv, versions, timestamps) and a .provenance.json sidecar. New `src/tube_check_indep_arb.py` recomputes (A)-(E), (G), (W), (Ov) in arb from the chart file and f coefficients without importing the producing code. Rerun output is byte-identical to `charts_w030c.json` (sha 3237cf54...); independent recheck certifies all conditions at delta 5e-10, E ratio 0.999999999567; with delta 0, E fails on 39 charts (the margin depends on the Lemma 6.0 inflation).
- #3 Interval invariants: `INVARIANTS.md` plus runtime checks (InvariantError, not assert) in `rig.py`, `bnb2.py`, `chart_excl.py`.
- #4 Stuck boxes: `bnb2.py` persists stuck boxes in a checkpoint sidecar, reports the cumulative stuck count across resumes, adds HEPT_ABORT_ON_STUCK, and refuses a resume with no sidecar. `src/test_stuck_resume.py` passes (log in runs/). An obt k13 replay with the checks gives processed 1,066,185, stuck 0, counters identical to a1.

## Explicitly NOT fixed

- First-referee #1 (per-box certificates) is only partial: one obtuse slice has a certificate accepted by an independent checker (private repo collatz-loop, commit 9363a10). The full sweeps have none.
- First-referee #5 is open (stale text, uncertified dl_ref enclosure). Only the text items above were corrected; no certification of the dl_ref enclosure is added here.
- There are no per-box certificates for (M) and (O): 125,567,950 boxes were discarded by one interval engine (`rig.py` + `bnb2.py`), and every replay, including the referee's, reruns the same code.
- Other LOW items from the Fable report are not addressed in text or code: libm `pow` and the IEEE round-to-nearest assumption in the `rig.py` docstring (issue 3, partly covered by INVARIANTS.md), the unchecked q <= 1/2 condition in the tube scripts (issue 7; the referee measured max q = 0.0320472), and the d/rho margin remark.

## Path normalisation

Scripts and logs added on this branch had machine-specific absolute paths. They were normalised as follows; no measured value, count or hash was changed.

- Repo root, in any spelling (Windows backslash, forward slash, /c/..., /mnt/c/..., JSON-escaped): replaced by `<repo>/`, and the rest of that path uses `/` (e.g. `<repo>/src/rig.py`).
- Temporary directories (the per-user Temp folder, its 8.3 short form, /tmp): replaced by `<tmp>/`.
- Any other home-directory path: replaced by `<home>/`. The per-user Python site-packages directory (numpy and flint import paths) becomes `<home>/site-packages/`.
- Each touched log starts with the line `# paths normalised in v1.1: see CHANGES-v1.1.md`; the provenance JSON has the top-level key `path_normalisation`.
- Shell scripts (`runs/replay_infra.sh`, `runs/tube_indep.sh`, `runs/tube_prov.sh`) now start with `cd "$(dirname "$0")/.."` and call `python` from PATH. PYTHONPATH exports and the machine-local scheduling and flag-check lines were removed.
- Hashes: the sha256 values in these files are of file contents (src, runs inputs and outputs), none of which changed, so none was recomputed. Recomputed hashes: none. In the log lines `sha256 <path> <hash>` and in the provenance sha256 map only the path string changed, not the hash.

### Second pass: files already in the v1.0 tree

The same substitutions were applied to the v1.0 scripts and logs, with two additions: the repository root of the original working copy (its old folder name, `heptagon-packing`, under another parent) also becomes `<repo>/`, and the per-user Python site-packages path under the roaming profile becomes `<home>/site-packages/`.

- Logs `runs/replay_a1/{main_k39c,main_k5,obt_k13,obt_k30}.log`, `runs/sweep_{main_a1,main_a1r,main_a1s,obt_a1}_driver.log`, `runs/replay_a1.log`, `runs/dl_exact_cert.log`, `runs/tube_w030_fix.log`: paths normalised, first line `# paths normalised in v1.1: see CHANGES-v1.1.md`. In the last three, the scheduler lines (`<name>: request`, `GRANTED`, `<name>: released`, `hard commit cap`) were deleted; nothing else in them changed.
- Scripts `runs/replay_a1.sh` and `runs/k38_shards.sh`: now start with `cd "$(dirname "$0")/.."`, call `python` from PATH, PYTHONPATH removed.
- `NOTES.md`, `AUDIT-2026-11-04.md`, `AUDIT2-2026-11-05.md`: job-scheduler and interactive-use-flag wording replaced by neutral prose ("under a memory cap", "machine not in interactive use"); executable paths replaced by `python`. No numbers or results changed.
- Hashes recomputed: none. The logged SHA-256 values identify `src/rig.py`, `src/bnb2.py`, `src/chart_excl.py` and input data from v1.0.1. The hardening described above changed the three scripts. This text-only pass left the scripts and inputs untouched and changed only the paths beside the hashes. No stored hash covers any file edited in this pass.

- Cloud dashboard URLs in runs/sweep_*_driver.log (which carried the account name and app id) are replaced by `https://modal.com/apps/<account>/<env>/<app-id>`. No hashes are affected.
