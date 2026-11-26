"""Annealing of the index vortex with flips (flipmc.c with FLIP_MODB, FLIP_DISC, FLIP_CORE).
The vortex of vortex.py is written as a flip state with lattice labels taken modulo (1, 1, 1, 1, 1); flips act in
the disc |x| < Ract outside the frozen core |x| < 3; the energy is the number of vertices whose 1-map (or vertex
star, energy 'zero') is not a Penrose one.  Analysis: defect fraction and local offset phase c against the angle
about the core.  The local phase is the mean of Sum_k K_k over the vertices within graph distance 3, with labels
continued along edges from the vertex, plus 2.5, modulo 1."""
import os, sys, subprocess, numpy as np
from collections import deque
from vortex import vortex_tiling
from multigrid import position
from mcio import write_beta, read_state

BIN = os.environ.get('FLIPMC', './flipmc')
DIRV = np.eye(5, dtype=int)


def canon(K):
    K = np.atleast_2d(np.asarray(K, int))
    s = K.sum(1)
    m = np.floor_divide(s, 5)
    return K - m[:, None]


def write_vortex(prefix, Rgen=60.0, kappa=0.0):
    T = vortex_tiling(Rgen, kappa)
    mask = {}
    for t in T['tiles']:
        t = np.array(t)
        for j in range(4):
            a, b = t[j], t[(j + 1) % 4]
            d = b - a
            k = int(np.nonzero(d)[0][0]); neg = int(d[k] < 0)
            ka, kb = tuple(canon(a)[0]), tuple(canon(b)[0])
            mask[ka] = mask.get(ka, 0) | (1 << (2 * k + neg))
            mask[kb] = mask.get(kb, 0) | (1 << (2 * k + (1 - neg)))
    with open(prefix + '_init.txt', 'w') as f:
        f.write('%d\n' % len(mask))
        for k, m in mask.items():
            f.write('%d %d %d %d %d %d\n' % (*k, m))
    return len(mask), Rgen, float(np.sum(T['gamma']))


def run(init, prefix, T, n_hold, seed=7, Ract=55.0, energy='one', snap=0):
    beta = prefix + '_beta.txt'
    write_beta(beta, [1.0 / T, 1.0 / T])
    env = dict(os.environ, FLIP_MODB='1', FLIP_DISC=str(Ract), FLIP_CORE='3')
    if energy == 'zero':
        env['FLIP_ZERO'] = 'atlas0_masks.txt'
    cmd = [BIN, init, 'atlas_codes.txt', beta, '1', '1', '0', '1', str(n_hold), str(seed), str(snap), prefix]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True)
    return r.stderr


def analyse(fn, gsum, Ract=55.0, rmin=10.0, rmax=None, nbin=120, depth=3):
    """Angular profiles (bins of 360/nbin degrees, rmin < r < rmax): defect fraction of counted vertices and
    mean local phase (circular mean of 2 pi c)."""
    rmax = rmax or Ract - 5
    K, m, b, c = read_state(fn)
    K = canon(K)
    idx = {tuple(k): i for i, k in enumerate(K)}
    P = position(K)
    r = np.hypot(*P.T); th = np.arctan2(P[:, 1], P[:, 0])
    sel = np.nonzero((r > rmin) & (r < rmax))[0]
    steps = [(d, (1 - 2 * (d & 1)) * DIRV[d >> 1]) for d in range(10)]
    phase = np.full(len(K), np.nan)
    for i in sel:
        seen = {i: 0}
        rel = {i: np.zeros(5, int)}
        q = deque([i])
        while q:
            u = q.popleft()
            if seen[u] >= depth:
                continue
            for d, v in steps:
                if m[u] >> d & 1:
                    j = idx.get(tuple(canon(K[u] + v)[0]))
                    if j is not None and j not in seen:
                        seen[j] = seen[u] + 1
                        rel[j] = rel[u] + v
                        q.append(j)
        s = np.mean([K[i].sum() + rel[j].sum() for j in seen])
        phase[i] = (s + 2.5) % 1.0
    edges = np.linspace(-np.pi, np.pi, nbin + 1)
    prof_bad, prof_ph = np.zeros(nbin), np.zeros(nbin)
    for k in range(nbin):
        w = sel[(th[sel] >= edges[k]) & (th[sel] < edges[k + 1])]
        prof_bad[k] = b[w].mean() if len(w) else np.nan
        z = np.exp(2j * np.pi * phase[w])
        prof_ph[k] = (np.angle(z.mean()) / (2 * np.pi)) % 1.0 if len(w) else np.nan
    return dict(theta=0.5 * (edges[1:] + edges[:-1]), bad=prof_bad, phase=prof_ph, energy=b[c == 1].sum(),
                ncount=int((c == 1).sum()), P=P, b=b, c=c, K=K, m=m, ph_vertex=phase)


if __name__ == '__main__':
    os.makedirs('vxa', exist_ok=True)
    n, R, g = write_vortex('vxa/v60')
    print('vertices', n, 'sum gamma', g)


def continued_phase(A, rmin=20.0, rmax=40.0, nbin=90):
    """Local offset sum continued around the core: labels are carried along edges through the annulus
    rmin < r < rmax, cut along the negative x-axis; returns bin centres (radians) and the mean of
    Sum_k K_k + 2.5 per angular bin (rising by 5 once around a vortex)."""
    K, m, P = A['K'], A['m'], A['P']
    idx = {tuple(k): i for i, k in enumerate(K)}
    r = np.hypot(*P.T); th = np.arctan2(P[:, 1], P[:, 0])
    inA = (r > rmin) & (r < rmax)
    start = np.nonzero(inA & (th < -np.pi + 0.3))[0][0]
    rel = {start: K[start].copy()}
    q = deque([start])
    while q:
        u = q.popleft()
        for d in range(10):
            if not (m[u] >> d & 1):
                continue
            v = (1 - 2 * (d & 1)) * DIRV[d >> 1]
            j = idx.get(tuple(canon(K[u] + v)[0]))
            if j is None or not inA[j] or j in rel:
                continue
            if P[u, 0] < 0 and P[j, 0] < 0 and np.sign(P[u, 1]) != np.sign(P[j, 1]):
                continue                                    # do not cross the cut
            rel[j] = rel[u] + v
            q.append(j)
    ids = np.array(list(rel.keys())); s = np.array([rel[i].sum() for i in ids]) + 2.5
    edges = np.linspace(-np.pi, np.pi, nbin + 1)
    prof = np.array([s[(th[ids] >= edges[k]) & (th[ids] < edges[k + 1])].mean() for k in range(nbin)])
    return 0.5 * (edges[1:] + edges[:-1]), prof - np.round(prof[0])
