"""Index vortex: the cut displaced along (1, 1, 1, 1, 1) by delta(x) = theta/2 pi + kappa ln r around a centre.
delta winds by 1 around the centre, the offset sum by 5; the Burgers vector is (1, 1, 1, 1, 1), whose
projections onto the plane and onto the internal plane vanish."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import defaultdict
from matplotlib.collections import PolyCollection
from multigrid import position, cross2

ANG = 2 * np.pi * np.arange(5) / 5


E5 = np.stack([np.cos(ANG), np.sin(ANG)], 1)


def vortex_dual(box, gamma, xc=(0.0, 0.0), kappa=0.0, newton=40, a=2.0, winding=1):
    """Dual of the pentagrid f_k(x) = x.e_k + gamma_k + delta(x), delta = theta/2pi + kappa ln r.  Each crossing is
    solved with theta unwrapped about the angle of its starting point, so the branch cut never enters; labels
    K = floor(f) use the same branch, which keeps every tile consistent.  Duplicates are removed by position.
    winding w: delta = w theta/2pi + kappa ln r, Burgers vector w (1, 1, 1, 1, 1)."""
    xc = np.asarray(xc, float)
    x0, x1, y0, y1 = box
    corners = np.array([[x0, y0], [x1, y0], [x0, y1], [x1, y1]], float)
    hmax = abs(winding) + abs(kappa) * np.log(max(np.abs(corners).max(), 1.0) * 2) + 1.0
    tiles, kinds, seen = [], [], set()
    for r in range(5):
        for s in range(r + 1, 5):
            fr = corners @ E5[r] + gamma[r]; fs = corners @ E5[s] + gamma[s]
            nr = np.arange(np.floor(fr.min() - hmax), np.ceil(fr.max() + hmax) + 1)
            ns = np.arange(np.floor(fs.min() - hmax), np.ceil(fs.max() + hmax) + 1)
            NR, NS = [a.ravel() for a in np.meshgrid(nr, ns, indexing='ij')]
            Ai = np.linalg.inv(np.array([E5[r], E5[s]]))
            x = np.stack([NR - gamma[r], NS - gamma[s]], 1) @ Ai.T
            keep = (x[:, 0] > x0 - 2 * hmax) & (x[:, 0] < x1 + 2 * hmax) & (x[:, 1] > y0 - 2 * hmax) & (x[:, 1] < y1 + 2 * hmax)
            x, NR, NS = x[keep], NR[keep], NS[keep]
            th0 = np.arctan2(*(x - xc)[:, ::-1].T)
            # starts in the half-plane of the branch cut are solved on both branches
            left = np.nonzero(np.cos(th0) < 0.3)[0]
            x = np.concatenate([x, x[left]]); NR = np.concatenate([NR, NR[left]]); NS = np.concatenate([NS, NS[left]])
            th0 = np.concatenate([th0, th0[left] - 2 * np.pi * np.sign(th0[left])])

            def delta(x):
                d = x - xc
                r2 = np.maximum((d ** 2).sum(1), 1e-12)
                th = th0 + (np.arctan2(d[:, 1], d[:, 0]) - th0 + np.pi) % (2 * np.pi) - np.pi
                return winding * th / (2 * np.pi) + kappa * 0.5 * np.log(r2 + a * a), \
                    winding * np.stack([-d[:, 1], d[:, 0]], 1) / (2 * np.pi * r2[:, None]) + kappa * d / (r2 + a * a)[:, None]

            for _ in range(newton):
                dl, gd = delta(x)
                F = np.stack([x @ E5[r] + gamma[r] + dl - NR, x @ E5[s] + gamma[s] + dl - NS], 1)
                J = np.stack([E5[r] + gd, E5[s] + gd], 1)
                dx = np.linalg.solve(J, F[..., None])[..., 0]
                dx = np.clip(dx, -0.5, 0.5)
                x = x - dx
                if np.abs(dx).max() < 1e-13:
                    break
            dl, gd = delta(x)
            res = np.abs(np.stack([x @ E5[r] + gamma[r] + dl - NR, x @ E5[s] + gamma[s] + dl - NS], 1)).max(1)
            ok = (x[:, 0] >= x0) & (x[:, 0] <= x1) & (x[:, 1] >= y0) & (x[:, 1] <= y1) & (res < 1e-9) & \
                 (np.hypot(*(x - xc).T) > 1e-6)
            f = x[ok] @ E5.T + gamma + dl[ok][:, None]
            K = np.floor(f).astype(int)
            K[:, r] = NR[ok].astype(int); K[:, s] = NS[ok].astype(int)
            ur = np.zeros(5, int); ur[r] = 1
            us = np.zeros(5, int); us[s] = 1
            for k in K:
                t = (tuple(k - ur - us), tuple(k - us), tuple(k), tuple(k - ur))
                key = tuple(np.round(position(np.array(t)).mean(0), 6))
                if key in seen:
                    continue
                seen.add(key)
                tiles.append(t); kinds.append('fat' if (s - r) in (1, 4) else 'thin')
    return dict(tiles=tiles, kinds=np.array(kinds))


def vortex_tiling(R=30.0, kappa=0.0, gamma=None, xc=(0.0, 0.0), winding=1):
    """Tiles within a disc of radius R (edge lengths). Duplicates found on both sides of the branch cut are
    removed by position."""
    if gamma is None:
        gamma = -np.arange(5) / 5.0 + 0.1          # rays of the five extra lines at angles 72 k degrees
    g = R / 2.5 + 2
    T = vortex_dual((-g, g, -g, g), np.asarray(gamma, float), xc, kappa, winding=winding)
    sel = [i for i, t in enumerate(T['tiles']) if np.hypot(*position(np.array(t)).mean(0)) <= R]
    return dict(tiles=[T['tiles'][i] for i in sel], kinds=T['kinds'][sel], gamma=np.asarray(gamma, float), kappa=kappa,
                winding=winding)


def check_positions(T, rin):
    """Edges keyed by the positions of their ends: every edge with midpoint inside radius rin shared by exactly
    two tiles on opposite sides; tiles with non-positive area; edges used once (holes)."""
    edges = defaultdict(list)
    P = [position(np.array(t)) for t in T['tiles']]
    neg = 0
    for i, p in enumerate(P):
        neg += abs(cross2(p[1] - p[0], p[3] - p[0])) < 0.5
        for a in range(4):
            u, v = tuple(np.round(p[a], 6)), tuple(np.round(p[(a + 1) % 4], 6))
            edges[(u, v) if u < v else (v, u)].append(i)
    single, multi, same_side = [], 0, 0
    for (u, v), lst in edges.items():
        m = (np.array(u) + np.array(v)) / 2
        if np.hypot(*m) > rin:
            continue
        if len(lst) == 1:
            single.append((u, v))
        elif len(lst) > 2:
            multi += 1
        else:
            d = np.subtract(v, u)
            s = [cross2(d, P[j].mean(0) - np.array(u)) for j in lst]
            same_side += s[0] * s[1] >= 0
    return dict(nonpositive=neg, single_edges=single, multi=multi, same_side=same_side)


def degree_stats(T):
    deg = defaultdict(set)
    for t in T['tiles']:
        p = position(np.array(t))
        for a in range(4):
            u, v = tuple(np.round(p[a], 6)), tuple(np.round(p[(a + 1) % 4], 6))
            deg[u].add(v); deg[v].add(u)
    pts = np.array(list(deg.keys())); d = np.array([len(deg[tuple(p)]) for p in pts])
    return pts, d


def draw(T, fn, R, title=None, mark=True):
    fig = plt.figure(figsize=(9, 9))
    ax = fig.add_axes([0, 0, 1, 1])
    polys = [position(np.array(t)) for t in T['tiles']]
    fc = ['#23408e' if k == 'thin' else '#f3efe7' for k in T['kinds']]
    if mark:
        pts, d = degree_stats(T)
        hi = {tuple(p) for p, dd in zip(pts, d) if dd >= 8}
        for i, (p, k) in enumerate(zip(polys, T['kinds'])):
            if k == 'thin' and any(tuple(np.round(q, 6)) in hi for q in p):
                fc[i] = '#c0392b'
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors='#222222', linewidths=0.25))
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect('equal'); ax.axis('off')
    fig.savefig(fn, dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    R = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    kappa = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    T = vortex_tiling(R, kappa)
    chk = check_positions(T, R - 3)
    print('tiles', len(T['tiles']), 'degenerate', chk['nonpositive'], 'single edges', len(chk['single_edges']),
          'multi', chk['multi'], 'same side', chk['same_side'])
    for e in chk['single_edges'][:12]:
        print('  single edge', np.round(e, 3).tolist(), 'length %.3f' % np.hypot(*np.subtract(e[1], e[0])))
    pts, d = degree_stats(T)
    r = np.hypot(*pts.T); th = np.degrees(np.arctan2(pts[:, 1], pts[:, 0])) % 360
    inner = r < R - 3
    for a in range(0, 360, 36):
        sel = inner & (th >= a) & (th < a + 36) & (r > 3)
        print('sector %3d-%3d: vertices %4d  >=8 edges %.3f  ten %.3f' % (a, a + 36, sel.sum(), (d[sel] >= 8).mean(), (d[sel] == 10).mean()))
    draw(T, 'vortex_k%.2f.png' % kappa, R)


def figure(fn='vortex', R=80.0, kappas=(0.0, 0.08)):
    """vortex.png: the straight and the spiral index vortex, thin rhombi at vertices with >= 8 edges in red."""
    fig = plt.figure(figsize=(16, 8.3))
    for j, kap in enumerate(kappas):
        T = vortex_tiling(R, kap)
        chk = check_positions(T, R - 3)
        print('kappa', kap, 'tiles', len(T['tiles']), 'unmatched edges', len(chk['single_edges']), 'multi', chk['multi'], 'same side', chk['same_side'])
        ax = fig.add_axes([0.005 + 0.5 * j, 0.0, 0.49, 0.95])
        polys = [position(np.array(t)) for t in T['tiles']]
        pts, d = degree_stats(T)
        hi = {tuple(p) for p, dd in zip(pts, d) if dd >= 8}
        fc = []
        for p, k in zip(polys, T['kinds']):
            if k == 'thin':
                fc.append('#c0392b' if any(tuple(np.round(q, 6)) in hi for q in p) else '#23408e')
            else:
                fc.append('#f3efe7')
        ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors='#222222', linewidths=0.2))
        ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect('equal'); ax.axis('off')
        ax.set_title('index vortex, delta = theta/2pi' + ('' if kap == 0 else ' + (%.2f/2) ln(r^2 + 4)' % kap), fontsize=13)
    fig.savefig(fn + '.png', dpi=110)
    fig.savefig(fn + '.pdf')
