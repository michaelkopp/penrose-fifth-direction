"""Painting with c: a rhombus tiling whose local offset sum c(x) = sum_k gamma_k + 5 delta(x) follows an image.

The pentagrid is f_k(x) = x.e_k + gamma_k + delta(x) (multigrid.py), with sum gamma_k = 0 and delta = c/5;
the tile at grid point x lies near 5x/2.  Locally the dual is the generalised Penrose tiling with offset sum
c(x).  The share of tiles with at least one non-Penrose vertex star among their corners (the ink) rises from 0
at c = 0 to 0.90 at c = 0.45 (paint_calib.py), so an image of grey values g in [0, 1] is painted by
c = C(g), the inverse of that tone curve."""
import os, pickle, numpy as np
from multigrid import Field, multigrid_dual, position, E, check
from atlas import masks_from_tiles

HERE = os.path.dirname(os.path.abspath(__file__))
AT = pickle.load(open(os.path.join(HERE, 'penrose_atlas.pkl'), 'rb'))
ZERO = AT['zero']


def smooth(a, s):
    """Separable Gaussian filter of width s (in samples), edges continued."""
    if s <= 0:
        return np.array(a, float)
    r = int(np.ceil(4 * s)); k = np.exp(-0.5 * (np.arange(-r, r + 1) / s) ** 2); k /= k.sum()
    out = np.array(a, float)
    for ax in (0, 1):
        p = np.pad(out, [(r, r) if i == ax else (0, 0) for i in range(2)], mode='edge')
        n = out.shape[ax]
        out = sum(w * np.take(p, np.arange(i, i + n), axis=ax) for i, w in enumerate(k))
    return out


def bilinear(arr, iy, ix):
    ny, nx = arr.shape
    ix = np.clip(ix, 0, nx - 1.000001); iy = np.clip(iy, 0, ny - 1.000001)
    i0, j0 = np.floor(iy).astype(int), np.floor(ix).astype(int)
    fy, fx = iy - i0, ix - j0
    return ((1 - fy) * ((1 - fx) * arr[i0, j0] + fx * arr[i0, j0 + 1])
            + fy * ((1 - fx) * arr[i0 + 1, j0] + fx * arr[i0 + 1, j0 + 1]))


class ImageField(Field):
    """delta(x) = c(5x/2)/5, with c given on a grid of tile coordinates (cimg[iy, ix] at
    (X0 + ix h, Y0 + iy h)), smoothed with a Gaussian of width sigma (tile units)."""

    def __init__(self, cimg, X0, Y0, h, sigma):
        c = smooth(cimg, sigma / h)
        gy, gx = np.gradient(c, h)
        self.c, self.gx, self.gy, self.X0, self.Y0, self.dh = c, gx, gy, X0, Y0, h
        self.maxgrad = np.hypot(gx, gy).max()

    def at(self, P, arr):
        ix = (P[:, 0] - self.X0) / self.dh; iy = (P[:, 1] - self.Y0) / self.dh
        return bilinear(arr, iy, ix)

    def eval(self, x):
        P = 2.5 * np.asarray(x)
        n = len(P)
        d = self.at(P, self.c) / 5
        dd = np.stack([self.at(P, self.gx), self.at(P, self.gy)], 1) / 2     # d(c/5)/dx = (5/2) grad c / 5
        return np.zeros((n, 2)), np.zeros((n, 2, 2)), d, dd


def tone_curve(fn=os.path.join(HERE, 'paint_calib.npz'), cmax=0.45):
    """Ink share (tiles with a non-Penrose corner star) against c on [0, cmax], symmetrised in c -> 1 - c."""
    D = np.load(fn); c, cov = D['c'], D['res'][:, 8]
    sel = c <= cmax + 1e-9
    cs = c[sel]; covs = 0.5 * (cov[sel] + np.interp(1 - cs, c, cov))
    return cs, np.maximum.accumulate(covs)


def c_of_grey(g, fn=os.path.join(HERE, 'paint_calib.npz')):
    """c giving ink share g * 0.9 (g = 0 white, g = 1 darkest)."""
    cs, cov = tone_curve(fn)
    return np.interp(np.clip(g, 0, 1) * cov[-1], cov, cs)


def paint(cimg, X0, Y0, h, sigma=2.0, seed=3, margin=4.0, gamma=None, homotopy=0):
    """Tiling of the rectangle covered by cimg.  Returns T (multigrid_dual), masks, tile centres, ink flags."""
    F = ImageField(cimg, X0, Y0, h, sigma)
    ny, nx = np.shape(cimg)
    X1, Y1 = X0 + (nx - 1) * h, Y0 + (ny - 1) * h
    if gamma is None:
        rng = np.random.default_rng(seed)
        g = rng.uniform(-0.5, 0.5, 5); g -= g.mean()
    else:
        g = np.asarray(gamma, float)
    box = ((X0 - margin) / 2.5, (X1 + margin) / 2.5, (Y0 - margin) / 2.5, (Y1 + margin) / 2.5)
    T = multigrid_dual(box, field=F, gamma=g, homotopy=homotopy)
    masks = masks_from_tiles(T['tiles'])
    tiles = np.array(T['tiles'])                       # [N,4,5]
    cen = tiles.mean(1) @ E
    bad = np.array([[masks[tuple(q)] not in ZERO for q in t] for t in tiles])
    inside = (cen[:, 0] > X0) & (cen[:, 0] < X1) & (cen[:, 1] > Y0) & (cen[:, 1] < Y1)
    return dict(T=T, F=F, masks=masks, tiles=tiles, cen=cen, ink=bad.any(1), inside=inside,
                thin=T['kinds'] == 'thin', box=(X0, X1, Y0, Y1))


def polys(S):
    return np.asarray(S['tiles'], float) @ E                # [N,4,2]


def local_share(S, flag, nb=60):
    """Share of flagged tiles in square bins (for comparison with the target)."""
    X0, X1, Y0, Y1 = S['box']
    sel = S['inside']
    H, xe, ye = np.histogram2d(S['cen'][sel, 0], S['cen'][sel, 1], bins=nb, range=[[X0, X1], [Y0, Y1]])
    Hf, _, _ = np.histogram2d(S['cen'][sel & flag, 0], S['cen'][sel & flag, 1], bins=nb, range=[[X0, X1], [Y0, Y1]])
    return Hf / np.maximum(H, 1), xe, ye


SOLID = {(0, 0): '#ffffff', (0, 1): '#1d3270', (1, 0): '#ffffff', (1, 1): '#1d3270'}


def paint_picture(fn, width=240.0, sigma=1.0, out=None, gamma=None, style='ink', lines='#8f99b8'):
    """Paint an image file (dark = ink) with the given width in edge lengths.  style 'ink': c from the tone
    curve, tiles with a non-Penrose corner star dark, written to <out>.png/.pdf; 'plain': c = grey / 2 (black
    at c = 1/2, where stars of ten thin rhombi are most frequent), thin rhombi blue and fat rhombi white with
    outlines of colour lines (default a blue-grey halfway in lightness between the two; None for no
    outlines), written to <out>_plain.png/.pdf; 'both': both."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from paint_fig import INK, draw
    img = plt.imread(fn).astype(float)
    if img.max() > 1:
        img /= 255.0
    if img.ndim == 3:
        img = img[..., :3] @ np.array([0.299, 0.587, 0.114])
    grey = np.clip(1.0 - img[::-1], 0, 1)                   # rows upwards, dark = 1
    h = width / (grey.shape[1] - 1)
    X0, Y0 = -width / 2, -h * (grey.shape[0] - 1) / 2
    out = out or fn.rsplit('.', 1)[0] + '_painted'
    res = {}
    if style in ('ink', 'both'):
        res['ink'] = S = paint(c_of_grey(grey), X0, Y0, h, sigma=max(sigma, h), gamma=gamma)
        draw(S, INK, out)
    if style in ('plain', 'both'):
        res['plain'] = S = paint(0.5 * grey, X0, Y0, h, sigma=max(sigma, h), gamma=gamma)
        draw(S, SOLID, out + '_plain', lw=0.37 * 240.0 / width if lines else 0.0, ec=lines or 'none')
    return res


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 2 or (len(sys.argv) > 3 and sys.argv[3] not in ('ink', 'plain', 'both')):
        print('usage: python3 paint.py picture.png [width in edge lengths, default 240] [ink | plain | both] '
              '[outline colour of the plain rendering, e.g. #c9ad6a, or none]')
        sys.exit(1)
    res = paint_picture(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 240.0,
                        style=sys.argv[3] if len(sys.argv) > 3 else 'ink',
                        lines=(None if sys.argv[4] == 'none' else sys.argv[4]) if len(sys.argv) > 4 else '#8f99b8')
    for k, S in res.items():
        print('%s: %d tiles, %.3f of them with a non-Penrose corner star' % (k, S['inside'].sum(), S['ink'][S['inside']].mean()))
