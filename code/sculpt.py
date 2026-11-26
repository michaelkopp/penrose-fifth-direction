"""Golden-rhombus sculptures: roofs (pi(K), Sum K / 2) of rhombus tilings, all of whose faces are golden
rhombi, as buildable objects.

Geometry.  The edges are +-a_k, a_k = (e_k, 1/2), |a_k| = sqrt(5)/2, five of the six five-fold axes of an
icosahedron (63.43 degrees from the vertical).  A face spanned by a_j, a_k is a golden rhombus whose normal is
a two-fold axis; faces over fat rhombi are tilted by 31.72 degrees, faces over thin rhombi by 58.28 degrees.
Two faces sharing an edge a_k have normals among the five two-fold axes perpendicular to a_k, so the fold
angle at every edge is a multiple of 36 degrees (0, +-36, +-72, +-108; + ridge, - valley).

Functions: roof faces of a tiling, hinge (fold) statistics, node (vertex) types up to the rotations and
reflections that preserve {+-a_k}, angle defects, the sculptures (Penrose disc, steepest pentagonal pyramid,
helicoid of the index vortex), a watertight STL export, and renders."""
import struct, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import defaultdict, Counter
from matplotlib.collections import PolyCollection

ANG = 2 * np.pi * np.arange(5) / 5
E = np.stack([np.cos(ANG), np.sin(ANG)], 1)
A = np.concatenate([E, 0.5 * np.ones((5, 1))], 1)          # a_k
L3 = A                                                       # K (Z^5) -> R^3: K @ A


def faces(tiles, shift=None):
    """[N,4,3] roof faces of tiles (lists of 4 lattice points); shift: optional [N,5] added to the labels."""
    K = np.asarray(tiles, float)
    if shift is not None:
        K = K + np.asarray(shift, float)[:, None, :]
    return K @ L3


def upnormal(F):
    n = np.cross(F[:, 1] - F[:, 0], F[:, 3] - F[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    return n * np.sign(n[:, 2])[:, None]


def edges_of(F, nd=6):
    """Map edge (pair of rounded 3D vertex keys) -> list of face indices."""
    key = lambda p: tuple(np.round(p, nd))
    ed = defaultdict(list)
    for i, f in enumerate(F):
        for a in range(4):
            u, v = key(f[a]), key(f[(a + 1) % 4])
            ed[(u, v) if u < v else (v, u)].append(i)
    return ed


def hinges(F):
    """Fold angles (degrees; + ridge, - valley) at the edges shared by two faces."""
    n = upnormal(F); cen = F.mean(1)
    out = []
    for (u, v), lst in edges_of(F).items():
        if len(lst) != 2:
            continue
        i, j = lst
        ang = np.degrees(np.arccos(np.clip(n[i] @ n[j], -1, 1)))
        if ang < 1e-6:
            out.append(0.0); continue
        out.append(ang if n[i] @ (cen[j] - np.array(u)) < 0 else -ang)
    return np.round(np.array(out), 2)


# ---- nodes: vertex masks (bit d = 2k + s for the edge direction (1 - 2s) a_k) ----
def _perm(f):
    return [f(d >> 1, d & 1) for d in range(10)]

ROT72 = _perm(lambda k, s: 2 * ((k + 1) % 5) + s)            # rotation about the vertical axis
FLIP = _perm(lambda k, s: 2 * ((-k) % 5) + (s ^ 1))          # 180 degrees about the y-axis: a_k -> -a_{-k}
MIRROR = _perm(lambda k, s: 2 * ((-k) % 5) + s)              # reflection y -> -y (improper)


def _group(gens):
    G = {tuple(range(10))}
    while True:
        new = {tuple(g[p[d]] for d in range(10)) for p in G for g in gens} | G
        if new == G:
            return [list(p) for p in G]
        G = new

PROPER = _group([ROT72, FLIP])                               # D5, order 10
FULL = _group([ROT72, FLIP, MIRROR])                         # D5d, order 20


def act(p, m):
    return sum(1 << p[d] for d in range(10) if m >> d & 1)


def node_class(m, G):
    return min(act(p, m) for p in G)


def vertex_masks(F):
    """Edge-direction masks of the roof vertices (3D keys), with the vertices that are interior (closed fans)."""
    key = lambda p: tuple(np.round(p, 6))
    m = defaultdict(int); fan = defaultdict(int)
    for f in F:
        for a in range(4):
            for b in ((a + 1) % 4, (a + 3) % 4):
                d = f[b] - f[a]
                k = int(np.argmax(np.abs(d[:2] @ E.T)))
                s = 0 if d[:2] @ E[k] > 0 else 1
                m[key(f[a])] |= 1 << (2 * k + s)
            fan[key(f[a])] += 1
    return m, fan


def angle_defects(F):
    """360 degrees minus the sum of the face angles at each vertex with a closed fan (interior vertex)."""
    key = lambda p: tuple(np.round(p, 6))
    s = defaultdict(float); ed = edges_of(F)
    inc = defaultdict(set)
    for (u, v), lst in ed.items():
        inc[u].add(len(lst) == 2); inc[v].add(len(lst) == 2)
    for f in F:
        for a in range(4):
            u, v = f[(a + 1) % 4] - f[a], f[(a + 3) % 4] - f[a]
            s[key(f[a])] += np.degrees(np.arccos(np.clip(u @ v / (u @ u), -1, 1)))
    return {p: 360.0 - s[p] for p in s if inc[p] == {True}}


def clean_pinches(t, centre=(0.0, 0.0), r_split=None):
    """Remove tiles until no rim vertex is touched by more than two rim edges (a region whose boundary touches
    itself at a vertex has no manifold solid).  At such a vertex the incident tile nearest to the rim is dropped:
    the innermost one if the vertex lies inside radius r_split, the outermost one otherwise."""
    t = np.asarray(t)
    key = lambda q: tuple(np.round(q, 5))
    while True:
        P = t @ E
        cnt = Counter()
        for tile in P:
            for a in range(4):
                u, v = key(tile[a]), key(tile[(a + 1) % 4])
                cnt[(u, v) if u < v else (v, u)] += 1
        deg = Counter()
        for (u, v), k in cnt.items():
            if k == 1:
                deg[u] += 1; deg[v] += 1
        pinch = [q for q, d in deg.items() if d > 2]
        if not pinch:
            return t
        rc = np.hypot(*(P.mean(1) - centre).T)
        drop = set()
        for q in pinch:
            inc = [i for i in range(len(t)) if any(key(x) == q for x in P[i])]
            inner = r_split is not None and np.hypot(*(np.array(q) - centre)) < r_split
            drop.add(min(inc, key=lambda i: rc[i]) if inner else max(inc, key=lambda i: rc[i]))
        t = np.delete(t, sorted(drop), axis=0)


# ---- sculptures ----
def penrose_disc(R=24.0, gamma=(0.2,) * 5):
    from multigrid import multigrid_dual
    g = R / 2.5 + 2
    T = multigrid_dual((-g, g, -g, g), gamma=np.asarray(gamma, float))
    t = np.array(T['tiles']); c = t.mean(1) @ E
    t = clean_pinches(t[np.hypot(*c.T) <= R])
    return dict(tiles=t, F=faces(t), name='Penrose disc')


def rhombohedra(Tp, Tf, rmax):
    """Golden rhombohedra between the roofs of two tilings from multigrid_dual that agree away from the centre.
    A triple of grid lines (families i, j, m) whose triangle has opposite orientation in the two grids is one
    rhombohedron spanned by a_i, a_j, a_m; it is counted at each of its three crossings.  Returns the counts
    per orientation, the rhombohedron volumes and the volume between the roofs from the differing tiles."""
    import itertools
    vol = {t: abs(np.linalg.det(A[list(t)])) for t in itertools.combinations(range(5), 3)}

    def crossings(T):
        return {(r, s, t[2][r], t[2][s]): (np.array(t[2]), p) for (r, s), t, p in zip(T['rs'], T['tiles'], T['pts'])}
    Cp, Cf = crossings(Tp), crossings(Tf)
    cnt = Counter()
    for key, (kp, pp) in Cp.items():
        if key in Cf and np.hypot(*(2.5 * pp)) < rmax:
            r, s = key[:2]
            for m in set(range(5)) - {r, s}:
                cnt[tuple(sorted((r, s, m)))] += abs(kp[m] - Cf[key][0][m])
    N = {t: cnt[t] / 3 for t in vol}
    P = {tuple(map(tuple, t)) for t in np.asarray(Tp['tiles'])}
    F = {tuple(map(tuple, t)) for t in np.asarray(Tf['tiles'])}

    def V(ts):
        v = 0.0
        for t in ts:
            K = np.array(t, float); Q = K @ E
            d1, d2 = Q[1] - Q[0], Q[3] - Q[0]
            v += abs(d1[0] * d2[1] - d1[1] * d2[0]) * K.sum(1).mean() / 2
        return v
    return N, vol, V(P - F) - V(F - P)


def pyramid(Ap=20.0, frac=0.9, margin=3.0):
    """Steepest pentagonal pyramid (paint_relief.pyramid) cut along the pentagon c = 0 plus a margin."""
    from paint import paint
    from paint_relief import pyramid as pyr
    rc = Ap / ((3 - 5 ** 0.5) * frac) / np.cos(np.pi / 5)          # circumradius of the base pentagon
    L = rc + margin + 8
    xs, c = pyr(L=L, Ap=Ap, frac=frac)
    S = paint(c, xs[0], xs[0], xs[1] - xs[0], sigma=1.5, gamma=[0.2] * 5, homotopy=20)
    rp = np.max(-S['cen'] @ E.T, 1)                            # pentagonal radius (faces normal to -e_k)
    sel = S['inside'] & (rp < Ap / ((3 - 5 ** 0.5) * frac) + margin)
    t = clean_pinches(np.asarray(S['tiles'])[sel])
    return dict(tiles=t, F=faces(t), name='pentagonal pyramid', S=S, sel=sel, L=L, xs=xs, rc=rc)


def helicoid(R=16.0, turns=2, winding=4, r_in=None, gamma=None):
    """Index vortex of winding w (vortex.py, Burgers vector w (1,1,1,1,1)) lifted continuously: each tile is
    shifted by a multiple of b = (1,1,1,1,1) so that neighbouring tiles agree on their shared vertices, carried
    from tile to tile without crossing the seam theta = +-pi; turn j adds j w b.  The roof rises by 5w/2 per turn.  Tiles with centres inside r_in (default
    1.29 w + 1, outside which |grad c| = 5w/(2 pi r) is admissible) are removed, leaving a shaft.  Distances and
    angles are measured from the core P0 = Sum gamma_k e_k, and the faces are returned centred on it.  The
    default gamma_k = 0.1 - w k/5 makes rotation by 72 degrees about P0 a symmetry of the tiling, which in the
    roof is a five-fold screw axis (rotation by 72 degrees with a rise of w/2)."""
    from vortex import vortex_tiling
    gamma = 0.1 - winding * np.arange(5) / 5.0 if gamma is None else np.asarray(gamma, float)
    r_in = 1.29 * winding + 1.0 if r_in is None else r_in
    P0 = gamma @ E                                               # the core: tile at grid point x lies near 5x/2 + P0
    T = vortex_tiling(R=R + np.hypot(*P0) + 1, gamma=gamma, winding=winding)
    t = np.array(T['tiles']); p = t.mean(1) @ E - P0
    keep = (np.hypot(*p.T) > r_in) & (np.hypot(*p.T) <= R)
    t = clean_pinches(t[keep], centre=P0, r_split=(r_in + R) / 2)
    p = t.mean(1) @ E - P0
    th = np.arctan2(p[:, 1], p[:, 0])
    # lift: carry the shift by multiples of b from tile to tile through shared vertices, never across the seam
    # theta = +-pi, so that labels agree exactly on the cut annulus
    key = lambda q: tuple(np.round(q, 5))
    at = defaultdict(list)
    for i, tile in enumerate(t):
        for a, q in enumerate(tile @ E):
            at[key(q)].append((i, a))
    m = np.full(len(t), np.iinfo(int).min)
    i0 = int(np.argmin(np.abs(th) + 0.01 * np.abs(np.hypot(*p.T) - (r_in + R) / 2)))
    m[i0] = 0; queue = [i0]
    while queue:
        i = queue.pop()
        for a in range(4):
            for j, b in at[key(t[i, a] @ E)]:
                if m[j] != np.iinfo(int).min or abs(th[i] - th[j]) > np.pi:
                    continue
                d = t[i, a] - t[j, b]
                m[j] = m[i] + d[0]; queue.append(j)
    if (m == np.iinfo(int).min).any():
        raise ValueError('helicoid: %d tiles not reached by the lift' % (m == np.iinfo(int).min).sum())
    t = t + m[:, None, None] * np.ones(5, int)
    tt = np.concatenate([t + j * winding * np.ones(5, int) for j in range(turns)])
    return dict(tiles=tt, F=faces(tt) - np.array([P0[0], P0[1], 0.0]), name='helicoid', turns=turns, winding=winding, r_in=r_in,
                sheet=np.repeat(np.arange(turns), len(t)), planar=dict(tiles=list(map(lambda x: tuple(map(tuple, x)), t))))


# ---- solids and STL ----
def solid(F, mode='base', depth=1.0):
    """Closed triangle mesh: the roof on top; 'base': vertical walls down to the plane depth below the lowest
    vertex; 'slab': the roof shifted down by depth as the bottom, joined by walls (for the helicoid)."""
    tri, kind = [], []
    n = upnormal(F)
    for f, nn in zip(F, n):                                    # top, counter-clockwise seen from above
        q = f if np.cross(f[1] - f[0], f[3] - f[0])[2] > 0 else f[::-1]
        tri += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
        kind += [int(nn[2] < 0.7)] * 2
    zb = F[..., 2].min() - depth
    low = (lambda p: np.array([p[0], p[1], zb])) if mode == 'base' else (lambda p: p - np.array([0, 0, depth]))
    for f in F:                                                # bottom, clockwise seen from above
        q = f if np.cross(f[1] - f[0], f[3] - f[0])[2] > 0 else f[::-1]
        b = [low(p) for p in q]
        tri += [(b[0], b[2], b[1]), (b[0], b[3], b[2])]
        kind += [2, 2]
    # walls along boundary edges, oriented with the top face
    key = lambda p: tuple(np.round(p, 6))
    cnt = Counter()
    directed = []
    for f in F:
        q = f if np.cross(f[1] - f[0], f[3] - f[0])[2] > 0 else f[::-1]
        for a in range(4):
            u, v = q[a], q[(a + 1) % 4]
            cnt[frozenset((key(u), key(v)))] += 1
            directed.append((u, v))
    for u, v in directed:
        if cnt[frozenset((key(u), key(v)))] == 1:
            lu, lv = low(u), low(v)
            tri += [(v, u, lu), (v, lu, lv)]
            kind += [2, 2]
    return np.array(tri), np.array(kind)


def watertight(T):
    T = T[0] if isinstance(T, tuple) else T
    key = lambda p: tuple(np.round(p, 6))
    c = Counter()
    for t in T:
        for a in range(3):
            c[(key(t[a]), key(t[(a + 1) % 3]))] += 1
    bad = sum(1 for (u, v), k in c.items() if k != 1 or c.get((v, u), 0) != 1)
    return bad == 0, len(T)


def write_stl(T, fn, scale=10.0):
    """Binary STL, coordinates in mm for an edge of scale/10 * sqrt(5)/2 cm (scale 10: roof edge 11.18 mm)."""
    T = np.asarray(T[0] if isinstance(T, tuple) else T) * scale
    with open(fn, 'wb') as f:
        f.write(b'golden-rhombus roof'.ljust(80, b' '))
        f.write(struct.pack('<I', len(T)))
        for t in T:
            n = np.cross(t[1] - t[0], t[2] - t[0]); n = n / (np.linalg.norm(n) or 1)
            f.write(struct.pack('<12fH', *n, *t[0], *t[1], *t[2], 0))


# ---- render ----
ALU, BRASS = np.array([0.80, 0.82, 0.86]), np.array([0.78, 0.62, 0.30])


WALL = np.array([0.30, 0.31, 0.34])


def render(mesh, fn, az=-62.0, el=30.0, light=(-0.4, 0.3, 0.85), width=12.0, lw=0.15, bg='#1d2230', shade_z=0.0):
    """mesh = (triangles [N,3,3], kinds [N]) from solid(); faces turned away from the viewer are dropped and
    the rest drawn far to near.  Kinds 0, 1, 2: aluminium (31.7 degree faces), brass (58.3 degrees), walls.
    shade_z > 0 darkens faces by up to that fraction with depth below the highest point."""
    F, kind = mesh
    a, e = np.radians(az), np.radians(el)
    right = np.array([np.cos(a), np.sin(a), 0.0])
    view = np.array([-np.sin(a) * np.cos(e), np.cos(a) * np.cos(e), np.sin(e)])
    up = np.cross(right, view)                               # points upwards (positive z)
    right = np.cross(up, view)                               # so that (right, up, view) is right-handed
    n = np.cross(F[:, 1] - F[:, 0], F[:, 2] - F[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None]
    vis = n @ view > 1e-9
    F, kind, n = F[vis], kind[vis], n[vis]
    Lv = np.asarray(light, float); Lv /= np.linalg.norm(Lv)
    hv = Lv + view; hv /= np.linalg.norm(hv)
    diff = np.clip(n @ Lv, 0, None); spec = np.clip(n @ hv, 0, None) ** 24
    base = np.stack([ALU, BRASS, WALL])[kind]
    col = np.clip(base * (0.30 + 0.55 * diff)[:, None] + 0.18 * spec[:, None] * (kind < 2)[:, None], 0, 1)
    if shade_z > 0:
        z = F[..., 2].mean(1)
        col = col * (1 - shade_z * (z.max() - z) / max(np.ptp(z), 1e-9))[:, None]
    depth = F.mean(1) @ view
    o = np.argsort(depth)
    Q = np.stack([F @ right, F @ up], 2)[o]
    x0, x1 = Q[..., 0].min() - 2, Q[..., 0].max() + 2
    y0, y1 = Q[..., 1].min() - 2, Q[..., 1].max() + 2
    fig = plt.figure(figsize=(width, width * (y1 - y0) / (x1 - x0)))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(Q, facecolors=col[o], edgecolors=np.where((kind[o] < 2)[:, None], col[o] * 0.45, col[o]), linewidths=np.where(kind[o] < 2, lw, 0.05)))
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect('equal'); ax.axis('off')
    fig.patch.set_facecolor(bg)
    fig.savefig(fn + '.png', dpi=200, facecolor=bg); fig.savefig(fn + '.pdf', facecolor=bg); plt.close(fig)


def report(S):
    F = S['F']
    h = hinges(F)
    m, fan = vertex_masks(F)
    df = angle_defects(F)
    inner = [p for p in df]
    masks = [m[p] for p in inner]
    cp = Counter(node_class(x, PROPER) for x in masks); cf = Counter(node_class(x, FULL) for x in masks)
    d = np.array([df[p] for p in inner])
    hc = Counter(h.tolist())
    return dict(panels=len(F), hinges=len(h), hinge_types=dict(sorted(hc.items())), interior_nodes=len(inner),
                node_types_proper=len(cp), node_types_full=len(cf),
                defect_range=(float(d.min()), float(d.max())), defect_sum=float(d.sum()),
                defect_values=sorted(Counter(np.round(d, 2).tolist()).items()))


def hinge_chart(reports, fn='sculpt_hinges'):
    cats = [-108.0, -72.0, -36.0, 0.0, 36.0, 72.0, 108.0]
    cols = ['#8f99b8', '#c9ad6a', '#2b3a67']
    fig, ax = plt.subplots(figsize=(9, 4.6))
    w = 0.26
    for i, ((name, r), col) in enumerate(zip(reports, cols)):
        tot = sum(r['hinge_types'].values())
        ax.bar(np.arange(7) + (i - 1) * w, [r['hinge_types'].get(c, 0) / tot for c in cats], w, color=col, label=name)
    ax.set_xticks(range(7)); ax.set_xticklabels(['%+d' % c if c else '0' for c in cats])
    ax.set_xlabel('fold angle at the hinge (degrees; + ridge, - valley)', fontsize=11)
    ax.set_ylabel('share of hinges', fontsize=11); ax.grid(axis='y', alpha=0.3); ax.legend(fontsize=10)
    fig.tight_layout(); fig.savefig(fn + '.png', dpi=160); fig.savefig(fn + '.pdf'); plt.close(fig)


if __name__ == '__main__':
    import sys
    from multigrid import multigrid_dual
    out = []
    D = penrose_disc(24.0)
    P = pyramid(20.0)
    H = helicoid(R=16.0, turns=3, winding=4)
    for X, tag, mode, depth, el, sz in ((D, 'disc', 'base', 1.0, 32, 0.0), (P, 'pyramid', 'base', 1.0, 12, 0.45), (H, 'staircase', 'slab', 1.2, 24, 0.0)):
        r = report(X); out.append((X['name'], r))
        M = solid(X['F'], mode, depth)
        ok, ntri = watertight(M)
        ext = np.ptp(M[0][..., :2].reshape(-1, 2), 0).max()
        scale = 180.0 / ext
        write_stl(M, 'sculpt_%s.stl' % tag, scale=scale)
        print('%s: %d panels, %d hinges %s, %d interior nodes, node types %d (%d up to mirror images), '
              'angle defects %.2f..%.2f degrees; solid watertight %s, %d triangles; STL: largest width 180 mm, '
              'roof edge %.2f mm, height %.1f mm' % (X['name'], r['panels'], r['hinges'], r['hinge_types'],
              r['interior_nodes'], r['node_types_proper'], r['node_types_full'], *r['defect_range'], ok, ntri,
              np.sqrt(5) / 2 * scale, np.ptp(M[0][..., 2]) * scale), flush=True)
        print('   angle defects by value:', r['defect_values'], flush=True)
        render(M, 'sculpt_%s' % tag, el=el, shade_z=sz)
    hinge_chart([(n, r) for n, r in out])
    # rhombohedra between the pyramid and the flat Penrose roof
    S = P['S']
    xs = P['xs']
    box = ((xs[0] - 4) / 2.5, (xs[-1] + 4) / 2.5, (xs[0] - 4) / 2.5, (xs[-1] + 4) / 2.5)
    Tf = multigrid_dual(box, gamma=np.array([0.2] * 5))
    N, vol, Vb = rhombohedra(S['T'], Tf, P['rc'] + 4)
    ob = [t for t in N if np.prod([np.sign(A[i, :2] @ A[j, :2] + 0.25) for i, j in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))]) < 0]
    print('pyramid over the flat Penrose roof: %d oblate (volume %.4f each) and %d prolate (volume %.4f each) '
          'rhombohedra, total volume %.4f; volume between the roofs %.4f'
          % (sum(N[t] for t in ob), vol[ob[0]], sum(N[t] for t in N if t not in ob),
             vol[[t for t in N if t not in ob][0]], sum(N[t] * vol[t] for t in N), Vb))
