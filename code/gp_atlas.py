"""Vertex stars (absolute edge masks) of generalised Penrose tilings with sum gamma_k = c, and the frequency
of vertices with >= 8 edges, by c.  Writes atlas0_masks.txt (c = 0: the 62 Penrose vertex stars) and
atlas0_gp_masks.txt (union over c = 0, 0.1, ..., 0.9)."""
import numpy as np, sys
from multigrid import multigrid_dual, position
from atlas import masks_from_tiles

def stars(c, seed, R=14.0):
    rng = np.random.default_rng(seed)
    g = rng.uniform(-0.5, 0.5, 5); g = g - g.mean() + c / 5
    T = multigrid_dual((-R, R, -R, R), gamma=g)
    m = masks_from_tiles(T['tiles'])
    K = np.array(list(m)); p = position(K)
    inner = (np.abs(p) < R - 2.5).all(1)
    return [m[tuple(k)] for k, ok in zip(map(tuple, K), inner) if ok]

allm = {}
for c in np.round(np.arange(0.0, 1.0, 0.1), 2):
    ms = []
    for seed in (1, 2, 3):
        ms += stars(c, seed)
    ms = np.array(ms); deg = np.array([bin(x).count('1') for x in ms])
    allm[c] = set(ms.tolist())
    print('c=%.1f  vertices %d  distinct stars %d  deg>=8 %.4f  deg10 %.4f' % (c, len(ms), len(allm[c]), (deg >= 8).mean(), (deg == 10).mean()), flush=True)
with open('atlas0_masks.txt', 'w') as f:
    f.write('%d\n' % len(allm[0.0])); f.write('\n'.join(map(str, sorted(allm[0.0]))) + '\n')
union = set().union(*allm.values())
print('union over c:', len(union))
with open('atlas0_gp_masks.txt', 'w') as f:
    f.write('%d\n' % len(union)); f.write('\n'.join(map(str, sorted(union))) + '\n')
