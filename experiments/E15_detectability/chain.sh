#!/bin/bash
# usage: chain.sh SAT WAIT_PID DATE1 DATE2 ...   (runs run_match.py sequentially after WAIT_PID exits)
SAT=$1; W=$2; shift 2
while kill -0 $W 2>/dev/null; do sleep 30; done
cd /home/user/370
for D in "$@"; do python3 experiments/E15_detectability/run_match.py $D $SAT > experiments/E15_detectability/logs/${SAT}_${D//-/}.out 2>&1; done
