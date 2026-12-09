#!/usr/bin/bash
# Control replay of obtuse slice k13 with the invariant asserts and the stuck-persistence driver
# (branch infra-gaps). Expected, as in runs/replay_a1/obt_k13.log and Modal run a1:
# processed 1,066,185, stuck 0, done true.
cd /c/Users/hackathon/Documents/GitHub/heptagon-infra || exit 70
export PYTHONPATH=C:/Users/hackathon/AppData/Local/Packages/Claude_pzs8sxrjxfjjc/LocalCache/Roaming/Python/Python314/site-packages
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ -e /c/Users/hackathon/.compute-broker/GAMING ]; then echo "GAMING flag present: single process (this job is one process anyway)"; fi
rm -f runs/replay_infra.done
/c/Python314/python src/local_replay.py obt 13 runs/replay_infra
rc=$?
echo "rc=$rc $(date -u +%FT%TZ)" > runs/replay_infra.done
