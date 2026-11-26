"""Tone curves for painting with c: local statistics of the generalised Penrose tiling with sum gamma_k = c,
as functions of c.  Per vertex (interior): vertex star not Penrose, 1-map not Penrose, >= 8 edges, 10 edges,
index class; per tile: at least one corner with a non-Penrose star.  Writes paint_calib.npz."""
import sys, pickle, numpy as np
from multigrid import multigrid_dual, position
from atlas import masks_from_tiles, onemap

AT = pickle.load(open('penrose_atlas.pkl', 'rb'))
ZERO, ONE = AT['zero'], AT['one']


def vertex_flags(tiles, masks, rin):
    """Flags for vertices with |position| < rin (box norm)."""
    K = list(masks); P = position(np.array(K))
    inner = (np.abs(P) < rin).all(1)
    out = {}
    for k, ok in zip(K, inner):
        if not ok:
            continue
        m = masks[k]; deg = bin(m).count('1')
        out[k] = (m not in ZERO, onemap(masks, k) not in ONE, deg >= 8, deg == 10)
    return out


def tile_cover(tiles, flags, P_of, rin, which=0):
    n = hit = 0
    for t in tiles:
        c = np.mean([P_of(q) for q in t], 0)
        if (np.abs(c) < rin).all():
            n += 1
            hit += any(flags.get(q, (False,) * 4)[which] for q in t)
    return hit / max(n, 1)


def sample(c, seed, Rg=16.0):
    rng = np.random.default_rng(seed)
    g = rng.uniform(-0.5, 0.5, 5); g = g - g.mean() + c / 5
    T = multigrid_dual((-Rg, Rg, -Rg, Rg), gamma=g)
    masks = masks_from_tiles(T['tiles'])
    rin = 2.5 * Rg - 6
    fl = vertex_flags(T['tiles'], masks, rin)
    F = np.array(list(fl.values()), float)
    idx = np.array([sum(k) for k in fl])
    cov = tile_cover(T['tiles'], fl, lambda q: np.asarray(q, float) @ position(np.eye(5)), rin - 1, 0)
    return F.mean(0), cov, idx, len(F)


if __name__ == '__main__':
    cs = np.round(np.unique(np.concatenate([np.arange(0.0, 1.0001, 0.05), [0.01, 0.02, 0.03, 0.97, 0.98, 0.99]])), 3)
    seeds = range(1, 1 + int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    res = []
    for c in cs:
        Fs, covs, idxs, ns = [], [], [], 0
        for sd in seeds:
            F, cov, idx, n = sample(c, sd)
            Fs.append(F); covs.append(cov); idxs.append(idx); ns += n
        Fs = np.array(Fs); idx = np.concatenate(idxs)
        hist = np.bincount((idx - idx.min()), minlength=8)[:8] / len(idx)
        res.append(np.concatenate([Fs.mean(0), Fs.std(0) / np.sqrt(len(Fs)), [np.mean(covs), np.std(covs) / np.sqrt(len(covs)), ns]]))
        print('c=%.2f  star %.3f  one %.3f  deg8 %.4f  deg10 %.4f  cover %.3f  n %d  index classes %s'
              % (c, *Fs.mean(0), np.mean(covs), ns, np.round(np.sort(hist)[::-1][:6], 3)), flush=True)
    np.savez('paint_calib.npz', c=cs, res=np.array(res))
