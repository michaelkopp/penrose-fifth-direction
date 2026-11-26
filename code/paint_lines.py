"""Where the ink lies at small c: for flat generalised Penrose tilings with offset sum c (box of 210 x 210
edge lengths), the ink share of every grid line (tiles dual to crossings on it, lines with more than 40
tiles), the number of lines inked over more than half their length, the share of all ink on them, and the
phase (n - gamma_k) tau mod 1 of those lines."""
import pickle, numpy as np
from collections import Counter
from multigrid import multigrid_dual, E
from atlas import masks_from_tiles

ZERO = pickle.load(open('penrose_atlas.pkl', 'rb'))['zero']
TAU = (1 + 5 ** 0.5) / 2

if __name__ == '__main__':
    for c in (0.02, 0.05, 0.1):
        rng = np.random.default_rng(5); g = rng.uniform(-0.5, 0.5, 5); g = g - g.mean() + c / 5
        T = multigrid_dual((-50, 50, -50, 50), gamma=g)
        M = masks_from_tiles(T['tiles'])
        tiles = np.array(T['tiles']); cen = tiles.mean(1) @ E
        inn = (np.abs(cen) < 105).all(1)
        ink = np.array([any(M[tuple(q)] not in ZERO for q in t) for t in tiles])
        tot, hit = Counter(), Counter()
        for i, (r, s) in enumerate(T['rs']):
            if inn[i]:
                k = tiles[i, 2]
                for fam in (r, s):
                    tot[(fam, k[fam])] += 1; hit[(fam, k[fam])] += ink[i]
        fr = {L: hit[L] / tot[L] for L in tot if tot[L] > 40}
        strong = {L for L in fr if fr[L] > 0.5}
        on = sum(1 for i, (r, s) in enumerate(T['rs']) if inn[i] and ink[i]
                 and ((r, tiles[i, 2][r]) in strong or (s, tiles[i, 2][s]) in strong))
        ph = np.sort(np.mod([(L[1] - g[L[0]]) * TAU for L in strong], 1))
        print('c = %.2f  ink %.3f  lines %d, inked over > 1/2 of their length %d, carrying %.2f of the ink'
              % (c, ink[inn].mean(), len(fr), len(strong), on / ink[inn].sum()))
        print('   their phases:', np.round(ph, 2))
