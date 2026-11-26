"""Input/output for flipmc: initial Penrose patches, atlas codes, beta profiles, states."""
import numpy as np, pickle
from multigrid import multigrid_dual, default_gamma, position, internal
from atlas import masks_from_tiles, bits, neighbour, DANG

def write_init(fn, box_tiles, gamma=None):
    x0, x1, y0, y1 = box_tiles
    T = multigrid_dual((x0 / 2.5, x1 / 2.5, y0 / 2.5, y1 / 2.5), gamma=gamma)
    masks = masks_from_tiles(T['tiles'])
    with open(fn, 'w') as f:
        f.write('%d\n' % len(masks))
        for K, m in masks.items():
            f.write('%d %d %d %d %d %d\n' % (*K, m))
    return masks

def write_atlas(fn, atlas_pkl='penrose_atlas.pkl'):
    one = pickle.load(open(atlas_pkl, 'rb'))['one']
    codes = []
    for om in one:
        lo = hi = 0
        for i, fld in enumerate(om):
            if i < 6: lo |= fld << (10 * i)
            else: hi |= fld << (10 * (i - 6))
        codes.append((hi, lo))
    codes.sort()
    with open(fn, 'w') as f:
        f.write('%d\n' % len(codes))
        for hi, lo in codes:
            f.write('%d %d\n' % (lo, hi))

def write_beta(fn, values):
    with open(fn, 'w') as f:
        f.write('%d\n' % len(values))
        for v in values: f.write('%.10g\n' % v)

def read_state(fn):
    a = np.loadtxt(fn, skiprows=1, dtype=np.int64)
    K = a[:, :5]; mask = a[:, 5]; bad = a[:, 6]; counted = a[:, 7]
    return K, mask, bad, counted

def tiles_from_state(K, mask):
    """Rhombi from vertex masks: consecutive edges (by angle) at a vertex spanning less than 180 degrees."""
    U = np.eye(5, dtype=int)
    tiles = {}
    for k, m in zip(K, mask):
        ds = bits(int(m))
        if len(ds) < 2: continue
        ds = sorted(ds, key=lambda d: DANG[d])
        for i in range(len(ds)):
            a, b = ds[i], ds[(i + 1) % len(ds)]
            ang = (DANG[b] - DANG[a]) % (2 * np.pi)
            if ang >= np.pi - 1e-9: continue
            va = U[a >> 1] * (1 - 2 * (a & 1)); vb = U[b >> 1] * (1 - 2 * (b & 1))
            P = [tuple(k), tuple(k + va), tuple(k + va + vb), tuple(k + vb)]
            key = frozenset(P)
            if key not in tiles:
                kind = 'fat' if ((a >> 1) - (b >> 1)) % 5 in (1, 4) else 'thin'
                tiles[key] = (P, kind)
    tl = list(tiles.values())
    return dict(tiles=[t for t, _ in tl], kinds=np.array([k for _, k in tl]))

def write_periodic(prefix, n, m, gamma=None):
    from approximant import build, OX, OY
    C, T, M = build(n, m, gamma=gamma)
    with open(prefix + '_init.txt', 'w') as f:
        f.write('%d\n' % len(M))
        for K, mk in M.items():
            f.write('%d %d %d %d %d %d\n' % (*K, mk))
    with open(prefix + '_period.txt', 'w') as f:
        f.write(' '.join(map(str, C.t1)) + '\n' + ' '.join(map(str, C.t2)) + '\n')
        f.write('%.12f %.12f %.12f %.12f\n' % (C.Lx, C.Ly, OX, OY))
    return C
