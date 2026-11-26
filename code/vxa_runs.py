"""One annealing run of the index vortex: python3 vxa_runs.py T energy seed (energy 'one' or 'zero'), 20 000 sweeps."""
import sys
from vortex_anneal import run
T, energy, seed = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
tag = 'vxa/h_%s_T%.1f_s%d' % (energy, T, seed)
print(tag, run('vxa/v60_init.txt', tag, T, 20000, seed=seed, energy=energy, snap=1000), flush=True)
