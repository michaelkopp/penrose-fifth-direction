"""Large single-panel versions of vortex_anneal.png, without defect markers: one map per state and the two
angular profiles, written to vxa_fig/ as PNG (200 dpi) and PDF."""
import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from vortex_anneal import analyse, continued_phase
from vortex_anneal_fig import tiles

OUT = 'vxa_fig'
STATES = [('as constructed', 'vxa/r00_final.txt', 'constructed'),
          ('T = 1.2, 2 000 sweeps', 'vxa/h_one_T1.2_s7_snap_002000.txt', 'T1.2_2000'),
          ('T = 1.2, 20 000 sweeps', 'vxa/h_one_T1.2_s7_final.txt', 'T1.2_20000'),
          ('T = 1.6, 20 000 sweeps', 'vxa/h_one_T1.6_s7_final.txt', 'T1.6_20000'),
          ('T = 0.8, 20 000 sweeps', 'vxa/h_one_T0.8_s7_final.txt', 'T0.8_20000'),
          ('vertex-star energy, T = 0.6, 20 000 sweeps', 'vxa/h_zero_T0.6_s7_final.txt', 'stars_T0.6_20000')]
COLS = ['#888888', '#c97b1a', '#23408e', '#a61e4d', '#2b8a3e', '#7048e8']


def big_map(A, title, fn, R=52.0):
    T = tiles(A['K'], A['m'], R + 1)
    fig = plt.figure(figsize=(14, 14.6))
    ax = fig.add_axes([0.005, 0.005, 0.99, 0.95])
    polys = [p for p, k in T]
    fc = ['#23408e' if k == 'thin' else '#f3efe7' for p, k in T]
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors='#222222', linewidths=0.3))
    L = R + 1.6
    ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_aspect('equal'); ax.axis('off')
    fig.text(0.01, 0.975, 'Index vortex, %s (%d defect vertices)' % (title, A['energy']), fontsize=16, va='center')
    fig.savefig(fn + '.png', dpi=200); fig.savefig(fn + '.pdf'); plt.close(fig)


def profiles(states):
    for name, ylab, rr in (('phase', 'offset sum c, continued around the core', '20 < r < 40'),
                           ('defects', 'fraction of defect vertices', '10 < r < 50')):
        fig, ax = plt.subplots(figsize=(13, 6.5))
        for (lab, A), col in zip(states, COLS):
            if name == 'phase':
                tc, u = continued_phase(A); x, y = np.degrees(tc), u
            else:
                x, y = np.degrees(A['theta']), A['bad']
            ax.plot(x, y, '-', color=col, lw=1.6, label=lab)
        ax.set_xlim(-180, 180); ax.set_xticks(range(-180, 181, 36))
        ax.set_xlabel('angle about the core (degrees), ' + rr, fontsize=13); ax.set_ylabel(ylab, fontsize=13)
        ax.grid(alpha=0.3); ax.tick_params(labelsize=11)
        ax.legend(fontsize=11, loc='upper left' if name == 'phase' else 'upper right')
        fig.tight_layout()
        fn = os.path.join(OUT, 'vortex_anneal_' + name)
        fig.savefig(fn + '.png', dpi=200); fig.savefig(fn + '.pdf'); plt.close(fig)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    states = []
    for lab, f, tag in STATES:
        A = analyse(f, -1.5); states.append((lab, A))
        big_map(A, lab, os.path.join(OUT, 'vortex_anneal_map_' + tag))
    profiles(states)
