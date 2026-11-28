"""The painter's roof (Section 5.5 of the paper): checks on the five-fold Penrose disc (gamma_k = 1/5).

1. Cutting every rhombus along its short diagonal gives the Delaunay triangulation of the vertices
   (compared with scipy's Delaunay triangulation away from the rim; sums of opposite angles at every edge).
2. The roof h(K) = sum(K)/2 - alpha |y(K)|^2, y(K) = sum_k (gamma_k - K_k) e_{2k}: on every tile the heights at
   the ends of the long diagonal exceed those at the ends of the short diagonal by alpha*tau (fat) or alpha/tau
   (thin); |y| < tau; height range of the roof.
3. Shapes of the faces: the rise of every edge, the number of pairwise non-congruent faces on the five-fold disc
   and on a disc of a tiling without symmetry; the painter's sphere (40 faces, three shapes, convex).
4. Lang and Hayes's Rhombonia over the same tiling: every edge rises or falls by 1/2, fat tiles flat, thin tiles
   folded along their long diagonal; consistency of these conditions and the height range by radius.

python3 painter_roof.py [radius of the large disc, default 90]
"""
import sys, numpy as np
from collections import defaultdict, deque
from scipy.spatial import Delaunay
from sculpt import penrose_disc

TAU = (1 + 5 ** 0.5) / 2
E = np.array([[np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5)] for k in range(5)])
E2 = E[[(2 * k) % 5 for k in range(5)]]                 # e_{2k}: the internal plane
GAMMA = np.full(5, 0.2)


def tiles_of(R):
    t = np.asarray(penrose_disc(R)['tiles'], int)       # corners a, a+u_r, a+u_r+u_s, a+u_s
    return t


def long_short(t):
    """for each tile: (indices of the long-diagonal ends, of the short-diagonal ends, fat?)"""
    x = t @ E
    d02 = np.linalg.norm(x[:, 0] - x[:, 2], axis=1); d13 = np.linalg.norm(x[:, 1] - x[:, 3], axis=1)
    long02 = d02 > d13
    fat = np.minimum(d02, d13) > 1.0                     # short diagonal 2 sin 36 = 1.18 (fat), 2 sin 18 = 0.62 (thin)
    return long02, fat


def delaunay_check(t, R):
    V, inv = np.unique(t.reshape(-1, 5), axis=0, return_inverse=True)
    inv = inv.reshape(-1, 4); P = V @ E
    long02, fat = long_short(t)
    mine = set()
    for q, l in zip(inv, long02):
        for tri in ((q[0], q[1], q[3]), (q[1], q[2], q[3])) if l else ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
            mine.add(frozenset(tri))
    D = Delaunay(P)
    r = np.linalg.norm(P, axis=1); inner = lambda tri: max(r[list(tri)]) < R - 4
    theirs = {frozenset(s) for s in D.simplices if inner(s)}
    mine_in = {s for s in mine if inner(s)}
    # sums of the angles opposite to every interior edge
    opp = defaultdict(list)
    for s in mine:
        a, b, c = list(s)
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            u, v = P[i] - P[k], P[j] - P[k]
            opp[frozenset((i, j))].append(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
    sums = sorted({float(round(sum(v), 6)) for v in opp.values() if len(v) == 2})
    print('Delaunay: %d short-diagonal triangles and %d scipy triangles away from the rim; equal: %s'
          % (len(mine_in), len(theirs), mine_in == theirs))
    print('  sums of opposite angles at interior edges (degrees):', sums)


def roof_check(t, alpha=0.35):
    y = lambda K: (GAMMA - K) @ E2
    h = lambda K: K.sum(-1) / 2 - alpha * (y(K) ** 2).sum(-1)
    H = h(t)                                             # heights of the four corners of every tile
    long02, fat = long_short(t)
    d = np.where(long02, H[:, 0] + H[:, 2] - H[:, 1] - H[:, 3], H[:, 1] + H[:, 3] - H[:, 0] - H[:, 2])
    print('painter\'s roof, alpha = %.2f: long minus short diagonal, fat %.6f..%.6f (alpha tau = %.6f), thin %.6f..%.6f (alpha/tau = %.6f)'
          % (alpha, d[fat].min(), d[fat].max(), alpha * TAU, d[~fat].min(), d[~fat].max(), alpha / TAU))
    V = np.unique(t.reshape(-1, 5), axis=0)
    hv = h(V); yv = np.linalg.norm(y(V), axis=1)
    print('  max |y| = %.4f (< tau = %.4f); roof heights %.3f..%.3f, range %.3f; index sum(K)/2 range %.1f'
          % (yv.max(), TAU, hv.min(), hv.max(), hv.max() - hv.min(), (V.sum(1).max() - V.sum(1).min()) / 2))


def face_shapes(t, gamma, alpha=0.35):
    """number of faces and of pairwise non-congruent faces (side lengths to 1e-9); rises of the edges +u_k"""
    y = lambda K: (gamma - K) @ E2
    h = lambda K: K.sum(-1) / 2 - alpha * (y(K) ** 2).sum(-1)
    P = np.concatenate([t @ E, h(t)[..., None]], -1)
    long02, fat = long_short(t)
    tris = [q[c] for q, l in zip(P, long02) for c in (([0, 1, 3], [2, 3, 1]) if l else ([1, 2, 0], [3, 0, 2]))]
    T = np.array(tris)
    S = np.sort(np.stack([np.linalg.norm(T[:, i] - T[:, (i + 1) % 3], axis=1) for i in range(3)], 1), 1)
    V = np.unique(t.reshape(-1, 5), axis=0)
    rise = 0.5 - alpha + 2 * alpha * (y(V) @ E2.T)
    return len(T), len(np.unique(np.round(S, 9), axis=0)), rise.min(), rise.max()


def painters_sphere():
    """corners of the decagon (peak at the top) moved vertically onto the sphere of radius tau; below the decagon
    turned by 36 degrees: face shapes and convexity"""
    F = []
    for phi, sg in ((0.0, 1), (np.pi / 5, -1)):
        I = [np.array([np.cos(phi + 2 * np.pi * k / 5), np.sin(phi + 2 * np.pi * k / 5)]) for k in range(5)]
        up = lambda p: np.array([p[0], p[1], sg * np.sqrt(max(TAU ** 2 - p @ p, 0.0))])
        for k in range(5):
            k1, km = (k + 1) % 5, (k + 4) % 5
            fk, fm, tk = I[k] + I[k1], I[k] + I[km], I[k] + I[km] + I[k1]
            for tri in ((np.zeros(2), I[k], I[k1]), (I[k], fk, I[k1]), (I[k], fm, tk), (I[k], tk, fk)):
                F.append(np.array([up(p) for p in tri]))
    V = np.unique(np.round(np.concatenate(F), 6) + 0.0, axis=0)
    shapes = {}
    for f in F:
        key = tuple(float(x) for x in np.round(sorted(np.linalg.norm(f - np.roll(f, 1, 0), axis=1)), 4)); shapes[key] = shapes.get(key, 0) + 1
    worst = -np.inf                                     # largest distance of a vertex outside the plane of a face
    for f in F:
        n = np.cross(f[1] - f[0], f[2] - f[0]); n = n / np.linalg.norm(n) * np.sign(n @ f.mean(0))
        worst = max(worst, ((V - f[0]) @ n).max())
    convex = worst < 1e-5
    print("painter's sphere: %d vertices, %d faces, convex: %s (no vertex outside a face plane by more than %.1e); heights %s" % (len(V), len(F), convex, max(worst, 0), np.unique(np.round(V[:, 2], 4))))
    for k, n in shapes.items(): print('   %2d faces with sides %s' % (n, k))


def rhombonia(t):
    """steps of +-1/2 on every edge, all four equal on fat tiles, A, A, -A, -A on thin ones (corner a obtuse)"""
    key = lambda p, q: (p, q) if sum(p) < sum(q) else (q, p)
    sg = lambda p, q: 1 if sum(p) < sum(q) else -1
    cons = defaultdict(list)
    for q in t:
        a, b, c, d = map(tuple, q)
        u, v = (np.array(b) - a) @ E, (np.array(d) - a) @ E
        fat = abs(abs(u @ v) - np.cos(np.radians(72))) < 1e-6
        if fat != (u @ v > 0):                           # put the acute corner (fat) or the obtuse corner (thin) first
            a, b, c, d = b, c, d, a
        steps = [(a, b), (a, d), (b, c), (d, c)]
        rel = [1, 1, 1, 1] if fat else [1, 1, -1, -1]
        e0, s0 = key(*steps[0]), sg(*steps[0])
        for (p, r), m in zip(steps[1:], rel[1:]):
            cons[key(p, r)].append((e0, m * sg(p, r) * s0)); cons[e0].append((key(p, r), m * sg(p, r) * s0))
    X, bad, comps = {}, 0, 0
    for s in cons:
        if s in X: continue
        comps += 1; X[s] = 0.5; dq = deque([s])
        while dq:
            e = dq.popleft()
            for f, m in cons[e]:
                if f in X: bad += abs(X[f] - m * X[e]) > 1e-9
                else: X[f] = m * X[e]; dq.append(f)
    nb = defaultdict(list)
    for (p, q), x in X.items(): nb[p].append((q, x)); nb[q].append((p, -x))
    root = min(nb, key=lambda p: np.linalg.norm(np.array(p) @ E)); H = {root: 0.0}; dq = deque([root])
    while dq:
        p = dq.popleft()
        for q, x in nb[p]:
            if q not in H: H[q] = H[p] + x; dq.append(q)
    P = np.array(list(H)); hv = np.array([H[tuple(p)] for p in P]); r = np.linalg.norm(P @ E, axis=1)
    print('Rhombonia: %d tiles, contradictions %d, independent sign choices %d' % (len(t), bad // 2, comps))
    print('  height range within radius ' + ', '.join('%d: %.1f' % (R, np.ptp(hv[r < R])) for R in (5, 10, 20, 30, 45, 60, 90) if R <= r.max()))


if __name__ == '__main__':
    Rbig = float(sys.argv[1]) if len(sys.argv) > 1 else 90.0
    t30 = tiles_of(30.0)
    delaunay_check(t30, 30.0)
    roof_check(t30)
    tb = tiles_of(Rbig)
    roof_check(tb)
    for name, g in (('five-fold, gamma_k = 1/5', GAMMA), ('without symmetry', np.array([0.13, 0.31, 0.07, 0.24, 0.25]))):
        tt = tb if name.startswith('five') else np.asarray(penrose_disc(Rbig, gamma=tuple(g))['tiles'], int)
        n, k, r0, r1 = face_shapes(tt, g)
        print('faces of the painter\'s roof, %s, radius %g: %d faces, %d shapes, rises of the edges +u_k %.3f..%.3f' % (name, Rbig, n, k, r0, r1))
    n, k, r0, r1 = face_shapes(t30, GAMMA)
    print('   radius 30: %d faces, %d shapes, rises %.3f..%.3f' % (n, k, r0, r1))
    painters_sphere()
    rhombonia(tb)
