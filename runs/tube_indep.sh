#!/usr/bin/bash
# independent (A)-(E),(G),(W),(Ov) recheck of a chart file; $1 = charts json, $2 = tag
cd /c/Users/hackathon/Documents/GitHub/heptagon-infra
export PYTHONPATH=C:/Users/hackathon/AppData/Local/Packages/Claude_pzs8sxrjxfjjc/LocalCache/Roaming/Python/Python314/site-packages
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
CH=${1:-runs/charts_w030c.json}; TAG=${2:-w030c}
for D in 5e-10 0; do
  LOG=runs/tube_indep_${TAG}_d$D.log
  sha256sum src/tube_check_indep_arb.py $CH runs/f_w030.npy runs/dl_ref.json > $LOG
  /c/Python314/python src/tube_check_indep_arb.py $CH runs/f_w030.npy --delta $D --jsonl runs/tube_indep_${TAG}_d$D.jsonl >> $LOG 2>&1
  echo "exit $?" >> $LOG
  sha256sum runs/tube_indep_${TAG}_d$D.jsonl >> $LOG
done
touch runs/tube_indep_${TAG}.done
