#!/bin/bash
# Annealing of the index vortex: vxa/ and vortex_anneal.png, vortex_anneal.pdf (about 20 minutes on two cores).
# Needs atlas_codes.txt (python3 -c "from mcio import write_atlas; write_atlas('atlas_codes.txt')") and atlas0_masks.txt.
cd "$(dirname "$0")"
gcc -O3 -march=native -o flipmc flipmc.c -lm
mkdir -p vxa
python3 vortex_anneal.py                                   # vxa/v60_init.txt: the vortex of radius 60
python3 -c "from mcio import write_beta; write_beta('vxa/r00_beta.txt', [1.0, 1.0])"
FLIP_MODB=1 FLIP_DISC=55 FLIP_CORE=3 ./flipmc vxa/v60_init.txt atlas_codes.txt vxa/r00_beta.txt 1 1 0 0 0 7 0 vxa/r00
printf "1.2 one 7\n0.8 one 7\n1.6 one 7\n0.6 zero 7\n" | xargs -P 2 -L 1 python3 vxa_runs.py
python3 vortex_anneal_fig.py "T = 1.2, 2 000 sweeps" vxa/h_one_T1.2_s7_snap_002000.txt "T = 1.2, 20 000 sweeps" vxa/h_one_T1.2_s7_final.txt \
  "T = 1.6, 20 000 sweeps" vxa/h_one_T1.6_s7_final.txt "T = 0.8, 20 000 sweeps" vxa/h_one_T0.8_s7_final.txt \
  "vertex-star energy, T = 0.6, 20 000 sweeps" vxa/h_zero_T0.6_s7_final.txt
