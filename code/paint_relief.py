"""Wieringa relief: the roof (pi(K), Sum K / 2) of a tiling painted with a c field that rises by several units.
Every face is a golden rhombus; the large-scale height is (c - 5/2)/2, and in the plane the tiling shows
c mod 1 as contour bands.  Writes paint_relief_plan (a gentle dome, plan view with the ink colouring) and
paint_relief_pyramid, paint_relief_pyramid_top (the steepest pentagonal pyramid, oblique views), .png and .pdf."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from paint import paint, polys
from paint_fig import INK, draw
from multigrid import check

A, R = 6.0, 80.0                        # height of the c field and radius of the dome


def dome(h=0.5, L=98.0):
    xs = np.arange(-L, L + 1e-9, h)
    X, Y = np.meshgrid(xs, xs)
    r, th = np.hypot(X, Y), np.arctan2(Y, X)
    rho = R * (1 + 0.16 * np.cos(5 * (th - np.pi / 2)))
    u = np.clip(r / rho, 0, 1)
    return xs, A * (1 - u ** 2) ** 2


def pyramid(h=0.5, L=76.0, Ap=40.0, frac=0.9):
    """c = Ap + min_k g_k . x with the five vertex gradients g_k = (2/tau^2) frac (cos 72k, sin 72k) of the
    admissible pentagon: the steepest pentagonal pyramid, clipped at c = 0."""
    xs = np.arange(-L, L + 1e-9, h)
    X, Y = np.meshgrid(xs, xs)
    gk = (3 - 5 ** 0.5) * frac * np.stack([np.cos(2 * np.pi * np.arange(5) / 5), np.sin(2 * np.pi * np.arange(5) / 5)], 1)
    c = Ap + np.min(X[..., None] * gk[:, 0] + Y[..., None] * gk[:, 1], axis=-1)
    return xs, np.clip(c, 0, None)


def roof_faces(S):
    K = np.asarray(S['tiles'], float)                       # [N,4,5]
    P = K @ np.stack([np.cos(2 * np.pi * np.arange(5) / 5), np.sin(2 * np.pi * np.arange(5) / 5)], 1)
    z = 0.5 * K.sum(2)
    return np.concatenate([P, z[..., None]], 2)             # [N,4,3]


def render_roof(F, fn, az=-62.0, el=24.0, light=(-0.45, 0.35, 0.82), width=14.0, band=0.0, lw=0.08):
    a, e = np.radians(az), np.radians(el)
    right = np.array([np.cos(a), np.sin(a), 0.0])
    view = np.array([-np.sin(a) * np.cos(e), np.cos(a) * np.cos(e), np.sin(e)])   # towards the viewer
    up = np.cross(right, view)                               # points upwards (positive z)
    right = np.cross(up, view)                               # so that (right, up, view) is right-handed
    n = np.cross(F[:, 1] - F[:, 0], F[:, 3] - F[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None]
    n *= np.sign(n[:, 2])[:, None]                           # upward normals
    L = np.asarray(light) / np.linalg.norm(light)
    shade = 0.28 + 0.72 * np.clip(n @ L, 0, None)
    depth = F.mean(1) @ view
    o = np.argsort(depth)                                    # far first
    Q = np.stack([F @ right, F @ up], 2)[o]
    zc = F[:, :, 2].mean(1)
    t = (zc - zc.min()) / (zc.max() - zc.min())
    base = plt.get_cmap('cividis')(0.12 + 0.83 * t)[:, :3]   # height colouring
    if band > 0:                                             # alternate bands of height band
        base = base * np.where(np.floor(zc / band) % 2 == 0, 1.0, 0.78)[:, None]
    col = np.clip((0.35 + 0.65 * shade[:, None]) * base, 0, 1)[o]
    x0, x1 = Q[..., 0].min() - 3, Q[..., 0].max() + 3
    y0, y1 = Q[..., 1].min() - 3, Q[..., 1].max() + 3
    fig = plt.figure(figsize=(width, width * (y1 - y0) / (x1 - x0)))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.add_collection(PolyCollection(Q, facecolors=col, edgecolors=col * 0.55, linewidths=lw))
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    ax.set_aspect('equal'); ax.axis('off'); fig.patch.set_facecolor('#1d2230')
    fig.savefig(fn + '.png', dpi=200, facecolor=fig.get_facecolor()); fig.savefig(fn + '.pdf', facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == '__main__':
    xs, c = dome()
    S = paint(c, xs[0], xs[0], xs[1] - xs[0], sigma=1.0, gamma=[0.2] * 5)
    print('tiles %d  max |grad c| %.3f  roof height range %.1f' % (S['inside'].sum(), S['F'].maxgrad, A / 2), flush=True)
    if '--check' in sys.argv:
        print(check(S['T'], (-94, 94, -94, 94)), flush=True)
    sel = S['inside'] & (np.hypot(*S['cen'].T) < 96)
    F = roof_faces(S)[sel]
    e = np.linalg.norm(F[:, 1] - F[:, 0], axis=1)
    cosang = np.einsum('ij,ij->i', F[:, 1] - F[:, 0], F[:, 3] - F[:, 0]) / e ** 2
    print('edge lengths %.4f..%.4f  face angles %s deg' % (e.min(), e.max(), np.unique(np.round(np.degrees(np.arccos(np.abs(cosang))), 2))))
    Kc = np.asarray(S['tiles'])[sel].mean(1).sum(1)
    cc = np.interp(np.hypot(*S['cen'][sel].T), xs[xs >= 0], c[len(xs) // 2, xs >= 0])
    print('roof height vs (c - 5/2)/2 + 1: mean deviation %.3f' % np.mean(0.5 * Kc - (0.5 * (cc - 2.5) + 0.5 * 5 * 0.2)))
    Splan = dict(S); Splan['inside'] = sel
    draw(Splan, INK, 'paint_relief_plan', width=12.0)
    xs, c = pyramid()
    S = paint(c, xs[0], xs[0], xs[1] - xs[0], sigma=1.5, gamma=[0.2] * 5, homotopy=20)
    print('pyramid: tiles %d  max |grad c| %.3f  height %.1f' % (S['inside'].sum(), S['F'].maxgrad, c.max() / 2), flush=True)
    if '--check' in sys.argv:
        print(check(S['T'], (-72, 72, -72, 72)), flush=True)
    rp = np.max(-S['cen'] @ np.stack([np.cos(2 * np.pi * np.arange(5) / 5), np.sin(2 * np.pi * np.arange(5) / 5)], 1).T, 1)
    F = roof_faces(S)[S['inside'] & (rp < 40 / ((3 - 5 ** 0.5) * 0.9) + 8)]
    render_roof(F, 'paint_relief_pyramid', az=-72.0, el=13.0, band=1.0)
    near = np.hypot(*F[:, :, :2].mean(1).T) < 24
    render_roof(F[near], 'paint_relief_pyramid_top', az=-72.0, el=26.0, band=1.0, width=12.0, lw=0.4)
