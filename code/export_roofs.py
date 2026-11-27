"""Roof data for the 3D viewer of the website: for every tile its base lattice point and its two edge directions."""
import os, numpy as np, json, time
from sculpt import penrose_disc, pyramid, helicoid, E


def enc(t):
    out = []
    t = np.asarray(t)
    for tile in t:
        b = tile[0]
        d1 = tile[1] - tile[0]; d3 = tile[3] - tile[0]
        r = int(np.nonzero(d1)[0][0]); s = int(np.nonzero(d3)[0][0])
        assert d1[r] == 1 and d3[s] == 1 and abs(d1).sum() == 1 and abs(d3).sum() == 1
        assert (tile[2] - tile[0] == d1 + d3).all()
        out.append([int(x) for x in b] + [r, s])
    return out


def enc_roof(X):
    """name, centring offset and encoded tiles of a roof from sculpt.py"""
    F = np.asarray(X['F'])
    K = np.asarray(X['tiles'], float)
    shift = (K @ np.concatenate([E, 0.5 * np.ones((5, 1))], 1)) - F   # centring offset
    off = shift.reshape(-1, 3).mean(0)
    return dict(name=X['name'], offset=[round(float(v), 6) for v in off], tiles=enc(X['tiles']))


if __name__ == '__main__':
    t0 = time.time()
    D = penrose_disc(24.0); print('disc', len(D['tiles']), time.time() - t0)
    H = helicoid(R=16.0, turns=3, winding=4); print('helicoid', len(H['tiles']), time.time() - t0)
    P = pyramid(20.0); print('pyramid', len(P['tiles']), time.time() - t0)
    G = penrose_disc(42.0); print('glass', len(G['tiles']), time.time() - t0)      # the floor of the glass spheres
    for name, X in (('disc', D), ('staircase', H), ('pyramid', P), ('glass', G)):
        R = enc_roof(X)
        json.dump(R, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'roof_%s.json' % name), 'w'), separators=(',', ':'))
        print(name, len(R['tiles']), R['offset'])
