#!/usr/bin/bash
# paths normalised in v1.2 (see CHANGES-v1.2.md). At run time $O was a staging folder outside the repo; its
# src/, orig/, controls/ and runs/ are now <repo>/src/, runs/v1.2/orig/, runs/v1.2/controls/ and runs/v1.2/.
# v1.2 candidate: rerun original and patched tube checkers on the release inputs, then the controls.
# Run from Git Bash. Release tree is read only (cwd only; nothing is written there).
REL=<repo>
O=<repo>/runs/v1.2
T=<tmp>/hept_v12_ctl
PY=${PY:-/c/Python314/python}
TO=/usr/bin/timeout
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p $O/runs $T
cd $REL
CH=runs/charts_w030c.json
sha256sum $CH runs/f_w030.npy runs/dl_ref.json $O/orig/*.py $O/src/*.py > $O/runs/inputs.sha256
run() { # name, cmd...
  local name=$1; shift
  echo "### $name: $*" > $O/runs/$name.log
  local t0=$(date +%s)
  $TO 1500 "$@" >> $O/runs/$name.log 2>&1
  echo "exit $? secs $(( $(date +%s) - t0 ))" >> $O/runs/$name.log
}
# 1. originals (reproduce the logged margins)
run orig_glue    $PY $O/orig/tube_glue_arb.py $CH
run orig_recheck $PY $O/orig/tube_recheck_arb.py $CH
# 2. patched
run v12_glue     $PY $O/src/tube_glue_arb.py $CH
run v12_recheck  $PY $O/src/tube_recheck_arb.py $CH
run v12_indep_d5e-10 $PY $O/src/tube_check_indep_arb.py $CH runs/f_w030.npy --delta 5e-10 --jsonl $O/runs/v12_indep_d5e-10.jsonl
run v12_indep_d0     $PY $O/src/tube_check_indep_arb.py $CH runs/f_w030.npy --delta 0 --jsonl $O/runs/v12_indep_d0.jsonl
# 3. controls
$PY $O/controls/hept_v12_make_controls.py $CH $T > $O/runs/controls_make.log 2>&1
run C1_glue_rho085      $PY $O/src/tube_glue_arb.py $T/C1_rho085.json
run C2a_recheck_off992  $PY $O/src/tube_recheck_arb.py $T/C2a_off992.json
run C2b_recheck_Jwide5  $PY $O/src/tube_recheck_arb.py $T/C2b_Jwide5.json
run C3a_indep_eta992    $PY $O/src/tube_check_indep_arb.py $T/C3a_eta992.json runs/f_w030.npy --delta 5e-10 --limit 993
run C3b_indep_rho0half  $PY $O/src/tube_check_indep_arb.py $T/C3b_rho0half.json runs/f_w030.npy --delta 5e-10 --limit 3
run C4_selection        $PY $O/controls/hept_v12_c4_selection.py
# 4. original indep at 5e-10 (reproduce v1.1 log; last, optional)
run orig_indep_d5e-10 $PY $O/orig/tube_check_indep_arb.py $CH runs/f_w030.npy --delta 5e-10
touch $O/runs/ALL.done
