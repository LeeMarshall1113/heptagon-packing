#!/usr/bin/bash
# Control replay of obtuse slice k13 with the invariant asserts and the stuck-persistence driver
# (branch infra-gaps). Expected, as in runs/replay_a1/obt_k13.log and Modal run a1:
# processed 1,066,185, stuck 0, done true.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
rm -f runs/replay_infra.done
python src/local_replay.py obt 13 runs/replay_infra
rc=$?
echo "rc=$rc $(date -u +%FT%TZ)" > runs/replay_infra.done
