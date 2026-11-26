"""vortex_anneal.png: the index vortex before and after annealing with flips (1-atlas energy), and the angular
profiles of the local offset phase c and of the defect fraction at 10 < r < 50."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from vortex_anneal import analyse, canon, continued_phase
from multigrid import position
from atlas import bits, DANG

DIRV = np.eye(5, dtype=int)


def tiles(K, m, Rmax):
    out = {}
    for k, mk in zip(K, m):
        if np.hypot(*position(k[None])[0]) > Rmax:
            continue
        ds = sorted(bits(int(mk)), key=lambda d: DANG[d])
        for i in range(len(ds)):
            a, b = ds[i], ds[(i + 1) % len(ds)]
            ang = (DANG[b] - DANG[a]) % (2 * np.pi)
            if len(ds) < 2 or ang >= np.pi - 1e-9:
                continue
            va = (1 - 2 * (a & 1)) * DIRV[a >> 1]; vb = (1 - 2 * (b & 1)) * DIRV[b >> 1]
            P = np.array([k, k + va, k + va + vb, k + vb])
            key = frozenset(map(tuple, canon(P)))
            if key not in out:
                out[key] = (position(P), 'fat' if ((a >> 1) - (b >> 1)) % 5 in (1, 4) else 'thin')
    return list(out.values())


def draw_state(ax, A, R=52.0, title=''):
    T = tiles(A['K'], A['m'], R + 1)
    polys = [p for p, k in T]
    fc = ['#23408e' if k == 'thin' else '#f3efe7' for p, k in T]
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors='#222222', linewidths=0.12))
    sel = (A['b'] == 1) & (A['c'] == 1)
    ax.plot(A['P'][sel, 0], A['P'][sel, 1], 'o', ms=1.6, color='#e8590c', mec='none')
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=11)


def make(runs, nmaps=4, fn='vortex_anneal'):
    init = analyse('vxa/r00_final.txt', -1.5)
    states = [('as constructed', init)]
    for lab, f in runs:
        states.append((lab, analyse(f, -1.5)))
    fig = plt.figure(figsize=(18, 10.5))
    w = 1.0 / nmaps
    for j, (lab, A) in enumerate(states[:nmaps]):
        ax = fig.add_axes([0.003 + j * w, 0.40, w - 0.006, 0.53])
        draw_state(ax, A, title='%s\n%d defect vertices' % (lab, A['energy']))
    cols = ['#888888', '#c97b1a', '#23408e', '#a61e4d', '#2b8a3e', '#7048e8']
    axp = fig.add_axes([0.05, 0.06, 0.42, 0.27]); axb = fig.add_axes([0.56, 0.06, 0.42, 0.27])
    for (lab, A), col in zip(states, cols):
        th = np.degrees(A['theta'])
        tc, u = continued_phase(A)
        axp.plot(np.degrees(tc), u, '.-', color=col, lw=0.9, ms=2.5, label=lab)
        axb.plot(th, A['bad'], '.-', color=col, lw=0.9, ms=2.5, label=lab)
    axp.set_ylabel('offset sum c, continued around the core', fontsize=10)
    axb.set_ylabel('fraction of defect vertices', fontsize=10)
    for ax, rr in ((axp, '20 < r < 40'), (axb, '10 < r < 50')):
        ax.set_xlim(-180, 180); ax.set_xticks(range(-180, 181, 36))
        ax.set_xlabel('angle about the core (degrees), ' + rr, fontsize=10)
        ax.grid(alpha=0.3); ax.tick_params(labelsize=9)
    axp.legend(fontsize=8, loc='upper left')
    fig.text(0.005, 0.975, 'Index vortex annealed with flips (frozen rim at r > 55, frozen core at r < 3); '
             'orange dots: vertices whose 1-map is not a Penrose one', fontsize=11)
    fig.savefig(fn + '.png', dpi=105)
    fig.savefig(fn + '.pdf')
    return states


if __name__ == '__main__':
    make([(a, b) for a, b in zip(sys.argv[1::2], sys.argv[2::2])])
