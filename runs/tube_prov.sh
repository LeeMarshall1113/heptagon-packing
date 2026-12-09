#!/usr/bin/bash
# Rerun of the w030 tube (local_tube_arb.py) WITH a provenance block (referee 2026-12-08, item 2).
# Same argv as the run that produced charts_w030c.json: rho 6e-05, n 2, smax 0.05, HEPT_F f_w030.
cd /c/Users/hackathon/Documents/GitHub/heptagon-infra || exit 70
export PYTHONPATH=C:/Users/hackathon/AppData/Local/Packages/Claude_pzs8sxrjxfjjc/LocalCache/Roaming/Python/Python314/site-packages
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ -e /c/Users/hackathon/.compute-broker/GAMING ]; then echo "GAMING flag present: single process (this job is one process anyway)"; fi
rm -f runs/tube_prov.done
HEPT_F=runs/f_w030.npy /c/Python314/python src/local_tube_arb.py 6e-05 2 0.05 runs/tube_w030_prov.json > runs/tube_w030_prov.log 2>&1
rc=$?
echo "exit $rc" >> runs/tube_w030_prov.log
sha256sum runs/tube_w030_prov.json runs/charts_w030c.json >> runs/tube_w030_prov.log
echo "rc=$rc $(date -u +%FT%TZ)" > runs/tube_prov.done
