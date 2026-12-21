#!/bin/bash
# E10 step 1 for all modes (4 parallel workers). Logs in experiments/E10_search_posterior/out/
cd "$(dirname "$0")/../.."
run() { python3 experiments/E10_search_posterior/sample.py "$@" > "experiments/E10_search_posterior/out/log_$1$( [ "$3" = --no2314 ] && echo _no2314).txt" 2>&1; }
(run LNAV 60000; run CMT 40000; run CMH 20000) &
(run CTT 60000; run CTH 30000) &
(run LNAV 60000 --no2314; run CMT 40000 --no2314; run CMH 20000 --no2314) &
(run CTT 60000 --no2314; run CTH 30000 --no2314) &
wait
