"""Vertex masks, 0-maps and 1-maps of rhombus tilings with edge vectors e_k,
and the 1-atlas of the Penrose tiling.

A vertex is a lattice point K in Z^5.  Direction d = 2k + (0 for +u_k, 1 for -u_k).
mask(K) = bit set of the directions of the edges at K.  At an interior vertex the
0-map (vertex star) is determined by the mask; the 1-map (all tiles with a vertex at
edge distance <= 1, Fernique-Lutfalla) by the masks of K and of its neighbours.
"""
import numpy as np
from collections import defaultdict
from multigrid import multigrid_dual, default_gamma, position, E

UNIT = np.eye(5, dtype=int)
DVEC = [UNIT[d >> 1] * (1 - 2 * (d & 1)) for d in range(10)]
DANG = np.array([np.arctan2((1 - 2 * (d & 1)) * E[d >> 1][1], (1 - 2 * (d & 1)) * E[d >> 1][0]) for d in range(10)])


def direction(delta):
    k = int(np.nonzero(delta)[0][0])
    return 2 * k + (0 if delta[k] > 0 else 1)


def masks_from_tiles(tiles):
    m = defaultdict(int)
    for t in tiles:
        for a in range(4):
            u, w = np.array(t[a]), np.array(t[(a + 1) % 4])
            d = direction(w - u)
            m[t[a]] |= 1 << d
            m[t[(a + 1) % 4]] |= 1 << (d ^ 1)
    return dict(m)


def bits(m):
    return [d for d in range(10) if m >> d & 1]


def neighbour(K, d):
    return tuple(np.array(K) + DVEC[d])


def onemap(masks, K):
    m = masks[K]
    return (m,) + tuple(masks.get(neighbour(K, d), -1) for d in bits(m))


# ---- isometries: rotation by 36 degrees maps +u_k -> -u_{k+3}; reflection y -> -y maps u_k -> u_{-k}
def rot36(d):
    k, s = d >> 1, d & 1
    return 2 * ((k + 3) % 5) + (s ^ 1)


def refl(d):
    k, s = d >> 1, d & 1
    return 2 * ((-k) % 5) + s


def group():
    gs = []
    for r in range(10):
        for f in (0, 1):
            def g(d, r=r, f=f):
                if f:
                    d = refl(d)
                for _ in range(r):
                    d = rot36(d)
                return d
            gs.append(g)
    return gs


G = group()


def act_mask(g, m):
    return sum(1 << g(d) for d in bits(m))


def act_onemap(g, om):
    m = om[0]
    nb = dict(zip(bits(m), om[1:]))
    m2 = act_mask(g, m)
    nb2 = {g(d): act_mask(g, x) for d, x in nb.items()}
    return (m2,) + tuple(nb2[d] for d in bits(m2))


def canon(om):
    return min(act_onemap(g, om) for g in G)


def penrose_atlas(radius_grid=22, seeds=(1, 2, 3, 4, 5, 6)):
    zero, one = set(), set()
    for sd in seeds:
        T = multigrid_dual((-radius_grid, radius_grid, -radius_grid, radius_grid), gamma=default_gamma(sd))
        masks = masks_from_tiles(T['tiles'])
        R = 2.5 * radius_grid - 6
        for K, m in masks.items():
            p = position(K)
            if abs(p[0]) < R and abs(p[1]) < R:
                zero.add(m)
                one.add(onemap(masks, K))
    return zero, one


if __name__ == '__main__':
    zero, one = penrose_atlas()
    print('0-maps:', len(zero), 'absolute;', len({min(act_mask(g, m) for g in G) for m in zero}), 'up to isometry')
    print('1-maps:', len(one), 'absolute;', len({canon(o) for o in one}), 'up to isometry')
    # every isometric image should already be present
    print('closed under D10:', all(act_onemap(g, o) in one for o in one for g in G))
    import pickle
    pickle.dump(dict(zero=zero, one=one), open('penrose_atlas.pkl', 'wb'))
