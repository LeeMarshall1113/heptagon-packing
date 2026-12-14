#!/usr/bin/bash
# Rerun of the w030 tube (local_tube_arb.py) WITH a provenance block (referee 2026-12-08, item 2).
# Same argv as the run that produced charts_w030c.json: rho 6e-05, n 2, smax 0.05, HEPT_F f_w030.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
rm -f runs/tube_prov.done
HEPT_F=runs/f_w030.npy python src/local_tube_arb.py 6e-05 2 0.05 runs/tube_w030_prov.json > runs/tube_w030_prov.log 2>&1
rc=$?
echo "exit $rc" >> runs/tube_w030_prov.log
sha256sum runs/tube_w030_prov.json runs/charts_w030c.json >> runs/tube_w030_prov.log
echo "rc=$rc $(date -u +%FT%TZ)" > runs/tube_prov.done
