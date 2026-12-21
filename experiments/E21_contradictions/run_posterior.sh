#!/bin/bash
# MCMC-informed IS posterior runs (pmc.py run2): structure x EOF family x seed. 64 chains x 1500 AM steps, 4000 IS draws.
cd "$(dirname "$0")"
SEED=${1:-0}
for fam in 0 1; do
  for st in CTT/MACH+turn LNAV/MACH+turn CTT/LRC+turn LNAV/LRC+turn; do
    NUMBA_NUM_THREADS=1 python3 -u pmc.py "$st" $fam $SEED 64 1500 4000
  done
done
