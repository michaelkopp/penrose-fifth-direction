"""The painter's roof and the level roof (Section 5.5 of the paper).

1. Cutting every rhombus along its short diagonal gives the Delaunay triangulation of the vertices
   (compared with scipy's Delaunay triangulation away from the rim; sums of opposite angles at every edge).
2. Vertex stars as multisets of angles in units of 36 degrees, the level l = 2 at 334, -1 at 244, 0 otherwise, and
   the configurations of stars at the corners of the tiles (Table 3 of the paper), on discs of three Penrose tilings;
   on every tile the levels at the ends of the short diagonal exceed those at the ends of the long diagonal.
3. Shapes of the faces of the painter's roof (heights sum(K)/2 + lam l(K)) and of the level roof (lam l(K)), for
   generic lam and at lam = 0.15; all 5^7 rules with integer levels -2..2: which fold every tile along its short
   diagonal, and the fewest shapes.
4. The decagons: fold of every edge inside a decagon as a function of lam (peaks and pits of the golden roof, level
   roof); the stars on their rims.  The rhombic icosahedron folded by the same rule: convexity and shapes.
5. The painter's sphere (40 faces, three shapes, convex) and Lang and Hayes's Rhombonia over the same tiling.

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


STARS = ('1111222', '112222', '11233', '22222', '2224', '244', '334')
LEVEL = {'334': 2, '244': -1}
LAM = 0.15
TILINGS = (('five-fold, gamma_k = 1/5', (0.2,) * 5), ('gamma = (0.13, 0.31, 0.07, 0.24, 0.25)', (0.13, 0.31, 0.07, 0.24, 0.25)),
           ('gamma = (0.41, -0.22, 0.35, 0.09, 0.37)', (0.41, -0.22, 0.35, 0.09, 0.37)))


def stars_of(t):
    """vertex K -> its star, the sorted angles of the tiles at K in units of 36 degrees (complete stars only)"""
    long02, fat = long_short(t)
    ang = defaultdict(list)
    for q, l, f in zip(t, long02, fat):
        for i, K in enumerate(q):
            sharp = (i % 2 == 0) == l
            ang[tuple(K)].append((2 if sharp else 3) if f else (1 if sharp else 4))
    return {K: ''.join(map(str, sorted(L))) for K, L in ang.items() if sum(L) == 10}


def configurations(t, star):
    """(fat?, stars at the ends of the long diagonal, stars at the ends of the short diagonal) -> number of tiles"""
    long02, fat = long_short(t)
    conf = defaultdict(int)
    for q, l, f in zip(t, long02, fat):
        ks = [star.get(tuple(K)) for K in q]
        if None in ks: continue
        L, S = ((ks[0], ks[2]), (ks[1], ks[3])) if l else ((ks[1], ks[3]), (ks[0], ks[2]))
        conf[(bool(f), tuple(sorted(L)), tuple(sorted(S)))] += 1
    return dict(conf)


def triangles(t, star):
    """every face with complete stars: the three lattice points, the corner opposite the short diagonal first"""
    long02, _ = long_short(t)
    for q, l in zip(t, long02):
        for c in (([0, 1, 3], [2, 3, 1]) if l else ([1, 2, 0], [3, 0, 2])):
            T = [tuple(q[i]) for i in c]
            if all(K in star for K in T): yield T


def triangle_types(t, star):
    """faces up to translation: squared plane side lengths, golden heights relative to the first corner, stars"""
    out = set()
    for T in triangles(t, star):
        P = [np.array(K) @ E for K in T]; a = [sum(K) / 2 for K in T]
        d = tuple(round(float((P[i] - P[j]) @ (P[i] - P[j])), 9) for i, j in ((0, 1), (1, 2), (2, 0)))
        out.add((d, tuple(x - a[0] for x in a), tuple(star[K] for K in T)))
    return out


def shape_class(d, a, s, level, golden, lam=None):
    """the congruence class of a face: for lam None the generic class (squared plane length and the height difference
    a + b lam of every side, up to sign), otherwise the sorted side lengths at lam"""
    sides = []
    for n, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
        da, db = (a[i] - a[j]) if golden else 0.0, level[s[i]] - level[s[j]]
        if lam is None:
            sides.append((d[n],) + max((da, db), (-da, -db)))
        else:
            sides.append(round(float(np.sqrt(d[n] + (da + lam * db) ** 2)), 9))
    return tuple(sorted(sides))


def corner_roofs(R):
    level = {s: LEVEL.get(s, 0) for s in STARS}
    allconf, types = {}, set()
    for name, g in TILINGS:
        t = np.asarray(penrose_disc(R, gamma=g)['tiles'], int)
        star = stars_of(t)
        conf = configurations(t, star)
        assert set(star.values()) <= set(STARS)
        print('%s, radius %g: %d tiles, %d configurations of stars at the corners of a tile' % (name, R, len(t), len(conf)))
        for k, n in conf.items(): allconf[k] = allconf.get(k, 0) + n
        types |= triangle_types(t, star)
        if name.startswith('five'): t5, star5 = t, star
    print('configurations (tile, acute corners, obtuse corners, number in the three discs, levels short minus long diagonal):')
    for (f, L, S), n in sorted(allconf.items(), key=lambda kv: (not kv[0][0], kv[0][2], kv[0][1])):
        dl = sum(level[x] for x in S) - sum(level[x] for x in L)
        print('   %-4s %-20s %-18s %6d   %+d' % ('fat' if f else 'thin', ' '.join(L), ' '.join(S), n, dl))
    for golden, name in ((True, "painter's roof"), (False, 'level roof')):
        gen = {shape_class(*x, level, golden) for x in types}
        at = {shape_class(*x, level, golden, LAM) for x in types}
        fat = {shape_class(*x, level, golden) for x in types if max(x[0]) > 1}
        print('%s: %d shapes of face for generic lam (%d over fat tiles, %d over thin), %d at lam = %g' % (name, len(gen), len(fat), len(gen) - len(fat), len(at), LAM))
        for c in sorted({shape_class(*x, level, golden, LAM) for x in types}): print('      sides at lam = %g: %.4f %.4f %.4f' % ((LAM,) + c))
    # every rule with integer levels -2..2
    import itertools
    confs = [(L, S) for (_, L, S) in allconf]
    best = {True: [], False: []}; nfold = 0
    for vals in itertools.product(range(-2, 3), repeat=7):
        rule = dict(zip(STARS, vals))
        D = [sum(rule[x] for x in S) - sum(rule[x] for x in L) for L, S in confs]
        if not (min(D) > 0 or max(D) < 0): continue
        nfold += 1
        for golden in (True, False):
            best[golden].append((len({shape_class(*x, rule, golden) for x in types}), vals))
    for golden in (True, False):
        m = min(n for n, _ in best[golden])
        win = sorted({tuple(v - min(vals) for v in vals) for n, vals in best[golden] if n == m})
        print('rules with levels -2..2 that fold every tile along its short diagonal: %d; fewest shapes on the %s: %d, for (stars %s, up to a constant)'
              % (nfold, 'golden roof' if golden else 'plane', m, ' '.join(STARS)), win)
    # heights of the painter's roof on the five-fold disc
    V = list(star5)
    h = np.array([sum(K) / 2 + LAM * level[star5[K]] for K in V])
    print("painter's roof at lam = %g on the five-fold disc: heights %.2f..%.2f; level roof %.2f..%.2f" % (LAM, h.min(), h.max(), -LAM, 2 * LAM))
    return t5, star5, level


def decagons(t, star, level):
    """regular decagons: a vertex of star 22222 whose five neighbours have the star 334.  Peaks and pits of the golden
    roof, the stars on the rims; the fold s = s0 + s1 lam of every edge inside a decagon (> 0 ridge, < 0 valley)"""
    nbr = defaultdict(set)
    for q in t:
        for i in range(4):
            a, b = tuple(q[i]), tuple(q[(i + 1) % 4]); nbr[a].add(b); nbr[b].add(a)
    count = defaultdict(int)
    for K, s in star.items():
        if s != '22222' or len(nbr[K]) != 5 or any(star.get(I) != '334' for I in nbr[K]): continue
        x0 = np.array(K) @ E; on = lambda c: abs(np.linalg.norm(np.array(c) @ E - x0) - TAU) < 1e-6
        fs = {c for I in nbr[K] for c in nbr[I] if on(c)}
        rim = fs | {c for f in fs for c in nbr[f] if on(c)}
        if len(rim) != 10 or any(c not in star for c in rim): continue
        peak = all(sum(I) < sum(K) for I in nbr[K])
        outer = tuple(sorted(star[c] for c in rim if '4' in star[c]))
        assert all(level[star[c]] == 0 for c in rim if '4' not in star[c])
        count[('peak' if peak else 'pit', outer)] += 1
    print('decagons on the five-fold disc (golden roof, stars at the five rim corners of obtuse angle 144 deg):')
    for k, n in sorted(count.items()): print('   ', k, n)
    I = [np.array([np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5)]) for k in range(5)]
    def cap(g, lt, lam):
        """centre, inner pentagon, outer corners f (level 0) and t (level lt); g = -1 peak, +1 pit, 0 level roof"""
        P = {'c': np.zeros(3)}
        for k in range(5):
            P['I', k] = np.array([*I[k], g / 2 + 2 * lam])
            P['f', k] = np.array([*(I[k] + I[(k + 1) % 5]), g])
            P['t', k] = np.array([*(I[k] + I[(k + 4) % 5] + I[(k + 1) % 5]), 1.5 * g + lt * lam])
        T = []
        for k in range(5):
            k1, km = (k + 1) % 5, (k + 4) % 5
            T += [['c', ('I', k), ('I', k1)], [('I', k), ('f', k), ('I', k1)], [('I', k), ('f', km), ('t', k)], [('I', k), ('t', k), ('f', k)]]
        return P, T
    def fold(P, T):
        ed = defaultdict(list)
        for tr in T:
            for i in range(3): ed[frozenset((tr[(i + 1) % 3], tr[(i + 2) % 3]))].append(tr[i])
        out = {}
        for e, L in ed.items():
            if len(L) != 2: continue
            a, b = list(e); A, B, C, D = P[a], P[b], P[L[0]], P[L[1]]
            n = np.cross(B - A, C - A); n = n if n[2] > 0 else -n
            out['-'.join(sorted(x if isinstance(x, str) else x[0] for x in e))] = -(n @ (D - A))
        return out
    for g, name in ((-1, 'peak of the golden roof'), (1, 'pit of the golden roof'), (0, 'level roof')):
        print('decagon at a %s: folds s0 + s1 lam (> 0 ridge) of the edges inside it' % name)
        for lt in (0, -1, 2):
            f0, f1 = fold(*cap(g, lt, 0.0)), fold(*cap(g, lt, 1.0))
            print('   t-corners of level %+d: ' % lt + ', '.join('%s %+.4f%+.4f lam%s' % (k, f0[k], f1[k] - f0[k], (' (zero at %.6f)' % (-f0[k] / (f1[k] - f0[k]))) if abs(f1[k] - f0[k]) > 1e-12 and -f0[k] / (f1[k] - f0[k]) > 1e-9 else '') for k in sorted(f0)))


def folded_icosahedron(t, star, level):
    """the rhombic icosahedron with every face cut along its short diagonal and the rings of five vertices (star 334
    on either half) moved away from the equator by 2 lam: strict convexity as a function of lam, shapes of faces, and
    the faces of the painter's roof congruent to them"""
    A3 = np.c_[E, np.full(5, 0.5)]; U = np.eye(5, dtype=int)
    F = []
    for j in range(5):
        for k in range(j + 1, 5):
            nrm = np.cross(A3[j], A3[k])
            for sg in (1, -1):
                b = np.zeros(5, int)
                for i in range(5):
                    if i not in (j, k) and sg * (A3[i] @ nrm) > 0: b = b + U[i]
                F.append(([b, b + U[j], b + U[j] + U[k], b + U[k]], E[j] @ E[k] > 0))
    def solid(lam):
        pos = lambda K: np.array([*(K @ E), K.sum() / 2 + {1: -2 * lam, 4: 2 * lam}.get(int(K.sum()), 0.0)])
        V, T = {}, []
        for Ks, acute in F:
            for K in Ks: V[tuple(K)] = pos(K)
            T += [[tuple(Ks[i]) for i in c] for c in (([0, 1, 3], [2, 3, 1]) if acute else ([1, 2, 0], [3, 0, 2]))]
        return V, T
    def margin(lam):
        V, T = solid(lam); c = np.mean(list(V.values()), 0); worst = -np.inf
        for tr in T:
            a, b, d = (V[x] for x in tr); n = np.cross(b - a, d - a); n /= np.linalg.norm(n)
            if n @ ((a + b + d) / 3 - c) < 0: n = -n
            worst = max(worst, max((V[x] - a) @ n for x in V if x not in tr))
        return worst
    lo, hi = 1e-6, 0.6
    assert margin(lo) < 0 and margin(hi) > 0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if margin(mid) < 0 else (lo, mid)
    V, T = solid(LAM)
    sides = lambda P: tuple(sorted(round(float(np.linalg.norm(P[i] - P[(i + 1) % 3])), 6) for i in range(3)))
    shapes = {sides([V[x] for x in tr]) for tr in T}
    roof = {tuple(round(x, 6) for x in shape_class(*y, level, True, LAM)) for y in triangle_types(t, star)}
    print('folded rhombic icosahedron: %d vertices, %d faces, strictly convex for 0 < lam < %.6f; at lam = %g %d shapes of face, %s of them faces of the painter\'s roof'
          % (len(V), len(T), lo, LAM, len(shapes), 'all' if shapes <= roof else 'not all'))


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
    t5, star5, level = corner_roofs(Rbig)
    decagons(t5, star5, level)
    folded_icosahedron(t5, star5, level)
    painters_sphere()
    rhombonia(t5)
