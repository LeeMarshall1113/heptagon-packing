#!/bin/bash
cd "$(dirname "$0")/.."
( python src/local_replay.py obt 30; python src/local_replay.py obt 13 ) &
( python src/local_replay.py main 5; python src/local_replay.py main 39c ) &
wait
