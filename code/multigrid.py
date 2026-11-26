"""Generalised pentagrid duality with curved cuts.

Family k (k = 0..4) consists of the level curves f_k(x) = n, n in Z, of
    f_k(x) = x . e_k + gamma_k + h_k(x),
with e_k = (cos 2 pi k/5, sin 2 pi k/5).  For h = 0 and sum(gamma) = 0 the dual
is the Penrose rhombus tiling (de Bruijn 1981).  The lift of the dual tiling
consists of the lattice points K = floor(f(x)) in Z^5, so the tiling is the
one selected by the 2-surface x -> f(x) in R^5: h = 0 is the flat cut, a
non-zero h a curved cut.  We parametrise
    h_k(x) = w(x) . e_{2k} + delta(x),
with w(x) in R^2 the phason field in the internal plane and delta(x) the
component along (1,1,1,1,1); the remaining (phonon) part only reparametrises
the surface and is omitted.
"""
import numpy as np


def cross2(a, b):
    a = np.asarray(a); b = np.asarray(b)
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]

TAU = (1 + 5 ** 0.5) / 2
ANG = 2 * np.pi * np.arange(5) / 5
E = np.stack([np.cos(ANG), np.sin(ANG)], 1)            # e_k
ES = np.stack([np.cos(2 * ANG), np.sin(2 * ANG)], 1)   # e_k^* = e_{2k}


class Field:
    """Phason field (w, delta) with gradients.  Subclasses implement
    eval(x) -> (w [N,2], dw [N,2,2], d [N], dd [N,2]); dw[i,a,b] = d w_a / d x_b."""

    def eval(self, x):
        n = len(x)
        return np.zeros((n, 2)), np.zeros((n, 2, 2)), np.zeros(n), np.zeros((n, 2))

    def h(self, x):
        w, dw, d, dd = self.eval(x)
        h = w @ ES.T + d[:, None]                          # [N,5]
        gh = np.einsum('ka,nab->nkb', ES, dw) + dd[:, None, :]   # [N,5,2]
        return h, gh


class Zero(Field):
    pass


def default_gamma(seed=1):
    rng = np.random.default_rng(seed)
    g = rng.uniform(-0.5, 0.5, 5)
    return g - g.mean()


def multigrid_dual(box, field=None, gamma=None, margin=1.0, newton=30, grid=None, homotopy=0):
    """Dual tiling of the curved pentagrid inside box = (x0, x1, y0, y1)
    (grid coordinates; the tiling is about 5/2 times larger).
    Returns dict with tiles (list of 4 lattice points each), types, crossing
    points, determinant check and vertex table.  homotopy = m > 0 follows every
    crossing while the field is scaled through t = 1/m, 2/m, ..., 1 (for fields
    whose crossings lie far from those of the flat grid)."""
    field = field or Zero()
    gamma = default_gamma() if gamma is None else np.asarray(gamma, float)
    EG = E if grid is None else np.asarray(grid, float)   # grid normals (tile edges stay e_k)
    x0, x1, y0, y1 = box
    corners = np.array([[x0, y0], [x1, y0], [x0, y1], [x1, y1]], float)
    # bound on |h| over the box from a sample
    xs = np.stack(np.meshgrid(np.linspace(x0, x1, 200), np.linspace(y0, y1, 60)), -1).reshape(-1, 2)
    hs, _ = field.h(xs)
    hmax = np.abs(hs).max() + margin
    tiles, kinds, pts, okdet, rs = [], [], [], [], []
    for r in range(5):
        for s in range(r + 1, 5):
            fr = corners @ EG[r] + gamma[r]
            fs = corners @ EG[s] + gamma[s]
            nr = np.arange(np.floor(fr.min() - hmax), np.ceil(fr.max() + hmax) + 1)
            ns = np.arange(np.floor(fs.min() - hmax), np.ceil(fs.max() + hmax) + 1)
            NR, NS = np.meshgrid(nr, ns, indexing='ij')
            NR, NS = NR.ravel(), NS.ravel()
            A = np.array([EG[r], EG[s]])
            Ainv = np.linalg.inv(A)
            rhs = np.stack([NR - gamma[r], NS - gamma[s]], 1)
            x = rhs @ Ainv.T
            # crude restriction before Newton
            keep = (x[:, 0] > x0 - 2 * hmax) & (x[:, 0] < x1 + 2 * hmax) & \
                   (x[:, 1] > y0 - 2 * hmax) & (x[:, 1] < y1 + 2 * hmax)
            x, NR, NS = x[keep], NR[keep], NS[keep]
            for t in ([1.0] if homotopy <= 0 else np.arange(1, homotopy + 1) / homotopy):
                for _ in range(newton):
                    h, gh = field.h(x)
                    F = np.stack([x @ EG[r] + gamma[r] + t * h[:, r] - NR,
                                  x @ EG[s] + gamma[s] + t * h[:, s] - NS], 1)
                    J = np.stack([EG[r] + t * gh[:, r], EG[s] + t * gh[:, s]], 1)   # [N,2,2]
                    dx = np.linalg.solve(J, F[..., None])[..., 0]
                    x = x - dx
                    if np.abs(dx).max() < 1e-12:
                        break
            h, gh = field.h(x)
            J = np.stack([EG[r] + gh[:, r], EG[s] + gh[:, s]], 1)
            det = np.linalg.det(J)
            res = np.abs(np.stack([x @ EG[r] + gamma[r] + h[:, r] - NR,
                                   x @ EG[s] + gamma[s] + h[:, s] - NS], 1)).max(1)
            inside = (x[:, 0] >= x0) & (x[:, 0] <= x1) & (x[:, 1] >= y0) & (x[:, 1] <= y1) & (res < 1e-8)
            x, NR, NS, det, h = x[inside], NR[inside], NS[inside], det[inside], h[inside]
            f = x @ EG.T + gamma + h
            K = np.floor(f).astype(int)
            K[:, r] = NR.astype(int)
            K[:, s] = NS.astype(int)
            ur = np.zeros(5, int); ur[r] = 1
            us = np.zeros(5, int); us[s] = 1
            for i in range(len(x)):
                k = K[i]
                tiles.append((tuple(k - ur - us), tuple(k - us), tuple(k), tuple(k - ur)))
            kinds += ['fat' if (s - r) in (1, 4) else 'thin'] * len(x)
            pts.append(x)
            okdet.append(np.sign(det) == np.sign(cross2(E[r], E[s])))
            rs += [(r, s)] * len(x)
    return dict(tiles=tiles, kinds=np.array(kinds), pts=np.concatenate(pts),
                okdet=np.concatenate(okdet), rs=rs, gamma=gamma)


def position(K):
    return np.asarray(K, float) @ E


def internal(K):
    return np.asarray(K, float) @ ES


def check(T, box_inner):
    """Validity: crossing orientations preserved and every interior edge
    shared by exactly two tiles lying on opposite sides."""
    from collections import defaultdict
    edges = defaultdict(list)
    for t_i, t in enumerate(T['tiles']):
        for a in range(4):
            u, v = t[a], t[(a + 1) % 4]
            key = (u, v) if u < v else (v, u)
            edges[key].append(t_i)
    x0, x1, y0, y1 = box_inner
    bad = 0
    nint = 0
    for (u, v), lst in edges.items():
        m = (position(u) + position(v)) / 2
        if x0 < m[0] < x1 and y0 < m[1] < y1:
            nint += 1
            if len(lst) != 2:
                bad += 1
                continue
            P = [np.mean([position(q) for q in T['tiles'][j]], 0) for j in lst]
            d = position(v) - position(u)
            s1 = cross2(d, P[0] - position(u))
            s2 = cross2(d, P[1] - position(u))
            if s1 * s2 >= 0:
                bad += 1
    return dict(flipped=int((~T['okdet']).sum()), bad_edges=bad, interior_edges=nint)


# ---------- independently wavy lines ----------
EP = np.stack([-np.sin(ANG), np.cos(ANG)], 1)          # e_k rotated by 90 degrees


class WavyLines:
    """Line n of family k:  x.e_k + gamma_k + eps_{k,n}(t) = n,  t = x.e_k^perp,
    with eps_{k,n}(t) = a(x1) xi_{k,n}(t),  xi a random sum of sinusoids, |xi| <= xi_max.
    Lines of one family never meet as long as a*xi_max < 1/2."""

    def __init__(self, envelope, nrange=(-80, 80), modes=6, lam=(6.0, 20.0), xi_max=0.45, seed=0):
        rng = np.random.default_rng(seed)
        self.n0 = nrange[0]
        N = nrange[1] - nrange[0] + 1
        self.q = 2 * np.pi / rng.uniform(lam[0], lam[1], (5, N, modes))
        self.ph = rng.uniform(0, 2 * np.pi, (5, N, modes))
        A = rng.uniform(0.3, 1.0, (5, N, modes))
        self.A = xi_max * A / A.sum(2, keepdims=True)
        self.env = envelope

    def eps(self, k, n, t, x1):
        i = (np.asarray(n) - self.n0).astype(int)
        arg = self.q[k, i] * t[..., None] + self.ph[k, i]
        xi = (self.A[k, i] * np.cos(arg)).sum(-1)
        dxi = -(self.A[k, i] * self.q[k, i] * np.sin(arg)).sum(-1)
        a, da = self.env(x1)
        return a * xi, a * dxi, da * xi          # value, d/dt (envelope frozen), d/dx1 via envelope

    def K(self, k, x, gamma):
        u = x @ E[k] + gamma[k]
        t = x @ EP[k]
        n0 = np.floor(u).astype(int)
        best = n0 - 2
        for d in (-1, 0, 1, 2):
            n = n0 + d
            e, _, _ = self.eps(k, n, t, x[:, 0])
            above = u + e - n > 0
            best = np.where(above & (n > best), n, best)
        return best


def wavy_dual(box, lines, gamma=None, newton=40):
    gamma = default_gamma() if gamma is None else np.asarray(gamma, float)
    x0, x1, y0, y1 = box
    corners = np.array([[x0, y0], [x1, y0], [x0, y1], [x1, y1]], float)
    tiles, kinds, pts, okdet = [], [], [], []
    for r in range(5):
        for s in range(r + 1, 5):
            fr = corners @ E[r] + gamma[r]
            fs = corners @ E[s] + gamma[s]
            nr = np.arange(np.floor(fr.min()) - 1, np.ceil(fr.max()) + 2)
            ns = np.arange(np.floor(fs.min()) - 1, np.ceil(fs.max()) + 2)
            NR, NS = np.meshgrid(nr, ns, indexing='ij')
            NR, NS = NR.ravel().astype(int), NS.ravel().astype(int)
            A = np.array([E[r], E[s]])
            x = np.stack([NR - gamma[r], NS - gamma[s]], 1) @ np.linalg.inv(A).T
            keep = (x[:, 0] > x0 - 3) & (x[:, 0] < x1 + 3) & (x[:, 1] > y0 - 3) & (x[:, 1] < y1 + 3)
            x, NR, NS = x[keep], NR[keep], NS[keep]
            for _ in range(newton):
                er, der, dar = lines.eps(r, NR, x @ EP[r], x[:, 0])
                es, des, das = lines.eps(s, NS, x @ EP[s], x[:, 0])
                F = np.stack([x @ E[r] + gamma[r] + er - NR, x @ E[s] + gamma[s] + es - NS], 1)
                gr = E[r] + der[:, None] * EP[r] + dar[:, None] * np.array([1.0, 0])
                gs = E[s] + des[:, None] * EP[s] + das[:, None] * np.array([1.0, 0])
                J = np.stack([gr, gs], 1)
                dx = np.linalg.solve(J, F[..., None])[..., 0]
                x = x - dx
                if np.abs(dx).max() < 1e-12:
                    break
            det = np.linalg.det(J)
            res = np.abs(F).max(1)
            inside = (x[:, 0] >= x0) & (x[:, 0] <= x1) & (x[:, 1] >= y0) & (x[:, 1] <= y1) & (res < 1e-8)
            x, NR, NS, det = x[inside], NR[inside], NS[inside], det[inside]
            K = np.stack([lines.K(k, x, gamma) for k in range(5)], 1)
            K[:, r] = NR
            K[:, s] = NS
            ur = np.zeros(5, int); ur[r] = 1
            us = np.zeros(5, int); us[s] = 1
            for i in range(len(x)):
                k = K[i]
                tiles.append((tuple(k - ur - us), tuple(k - us), tuple(k), tuple(k - ur)))
            kinds += ['fat' if (s - r) in (1, 4) else 'thin'] * len(x)
            pts.append(x)
            okdet.append(np.sign(det) == np.sign(cross2(E[r], E[s])))
    return dict(tiles=tiles, kinds=np.array(kinds), pts=np.concatenate(pts),
                okdet=np.concatenate(okdet), gamma=gamma)
