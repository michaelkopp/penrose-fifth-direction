"""Limits of painting with c (paint_limits.png/.pdf), three panels.
(a) ink share across a jump of c from 0 to 0.4 at x = 0, smoothed with a Gaussian of width sigma, against
the share predicted from the tone curve and the smoothed c.  (b) densities of the five thin orientations for
the ramp c = -s x against |det(e_r + g, e_s + g)|.  (c) the admissible gradients: the regular pentagon on whose
edges one thin orientation dies out, inradius 1/tau and circumradius 2/tau^2."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from paint import paint, tone_curve
from multigrid import check, E, cross2

TAU = (1 + 5 ** 0.5) / 2


def edge_profiles(sigmas=(0.5, 1.0, 3.0), h=0.5):
    xs = np.arange(-60, 60 + 1e-9, h); ys = np.arange(-30, 30 + 1e-9, h)
    X, Y = np.meshgrid(xs, ys)
    cs, cov = tone_curve()
    out = []
    for sg in sigmas:
        S = paint(np.where(X > 0, 0.4, 0.0), xs[0], ys[0], h, sigma=sg, seed=3)
        sel = S['inside'] & (np.abs(S['cen'][:, 1]) < 28)
        xb = np.arange(-20, 20.01, 1.0)
        prof = np.array([S['ink'][sel & (np.abs(S['cen'][:, 0] - x) < 1.0)].mean() for x in xb])
        pred = np.interp(np.interp(xb, xs, S['F'].c[len(ys) // 2]), cs, cov)
        out.append((sg, xb, prof, pred, check(S['T'], (-55, 55, -25, 25))))
    return out


PAIRS = [(0, 2), (1, 3), (2, 4), (0, 3), (1, 4)]          # the five thin orientations


def thin_densities(slopes=(0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6), h=0.25):
    """Thin rhombi of each orientation per unit area for the ramp c = -s x, measured and predicted:
    the crossings of families r and s have density |det(e_r + g, e_s + g)| / 6.25, g = grad c / 2."""
    xs = np.arange(-40, 40 + 1e-9, h); ys = np.arange(-30, 30 + 1e-9, h)
    X, Y = np.meshgrid(xs, ys)
    meas, pred = [], []
    for sl in slopes:
        S = paint(-sl * X, xs[0], ys[0], h, sigma=0.0, seed=3)
        rs = np.array(S['T']['rs']); p = 2.5 * S['T']['pts']
        inn = (np.abs(p[:, 0]) < 35) & (np.abs(p[:, 1]) < 25)
        meas.append([((rs == q).all(1) & inn).sum() / (70 * 50) for q in PAIRS])
        g = np.array([-sl / 2, 0.0])
        pred.append([abs(cross2(E[r] + g, E[q] + g)) / 6.25 for r, q in PAIRS])
    return np.array(slopes), np.array(meas), np.array(pred)


def ramp_validity(cases=((-1, 0.58), (-1, 0.66), (1, 0.74), (1, 0.80)), h=0.25):
    """Uniform ramps c = sign s x on 60 x 40 edge lengths: validity check of the dual."""
    xs = np.arange(-30, 30 + 1e-9, h); ys = np.arange(-20, 20 + 1e-9, h)
    X, Y = np.meshgrid(xs, ys)
    return [(sg, sl, check(paint(sg * sl * X, xs[0], ys[0], h, sigma=0.0, seed=3)['T'], (-25, 25, -15, 15)))
            for sg, sl in cases]


def bound(ph):
    """Largest admissible |grad c| in direction ph: vertices of the pentagon at 72 k degrees (2/tau^2),
    edges facing 36 + 72 k degrees (1/tau)."""
    d = ph % (2 * np.pi / 5) - np.pi / 5
    return (1 / TAU) / np.cos(d)


if __name__ == '__main__':
    EP = edge_profiles()
    for sg, xb, prof, pred, ch in EP:
        print('edge, sigma %.1f  %s' % (sg, ch))
    for sg, s_, ch in ramp_validity():
        print('ramp c = %+.2f x  %s' % (sg * s_, ch))
    sl, meas, pred = thin_densities()
    for a, m, p in zip(sl, meas, pred):
        print('slope %.2f  thin densities measured %s  predicted %s' % (a, np.round(m, 4), np.round(p, 4)))
    fig = plt.figure(figsize=(16, 5.2))
    ax = fig.add_axes([0.045, 0.13, 0.30, 0.80])
    cols = ['#121a30', '#2b8a3e', '#a61e4d']
    for (sg, xb, prof, pr, ch), col in zip(EP, cols):
        ax.plot(xb, prof, '.-', color=col, lw=1.4, ms=5, label='sigma = %.1f, tiling' % sg)
        ax.plot(xb, pr, '--', color=col, lw=1.0, label='sigma = %.1f, tone curve' % sg)
    ax.set_xlabel('distance from the jump of c (edge lengths)', fontsize=11)
    ax.set_ylabel('ink share (bins of width 2)', fontsize=11)
    ax.set_xlim(-20, 20); ax.set_ylim(0, 1.02); ax.grid(alpha=0.3); ax.legend(fontsize=8.5, loc='upper left')
    ax.set_title('(a) jump of c from 0 to 0.4', fontsize=11)
    ax1 = fig.add_axes([0.41, 0.13, 0.27, 0.80])
    pc = ['#23408e', '#c97b1a', '#7048e8', '#2b8a3e', '#a61e4d']
    ss = np.linspace(0, 1 / TAU, 100)
    for j, (q, col) in enumerate(zip(PAIRS, pc)):
        ax1.plot(sl, meas[:, j], 'o', color=col, ms=5)
        g = np.stack([-ss / 2, 0 * ss], 1)
        ax1.plot(ss, np.abs(cross2(E[q[0]] + g, E[q[1]] + g)) / 6.25, '-', color=col, lw=1.2, label='thin (%d, %d)' % q)
    ax1.axvline(1 / TAU, color='#888888', ls=':', lw=1)
    ax1.set_xlabel('slope s of the ramp c = -s x', fontsize=11); ax1.set_ylabel('thin rhombi per unit area', fontsize=11)
    ax1.set_xlim(0, 0.65); ax1.set_ylim(0, 0.18); ax1.grid(alpha=0.3); ax1.legend(fontsize=8.5, loc='upper left')
    ax1.set_title('(b) points: tilings; lines: |det(e_r + g, e_s + g)| / 6.25', fontsize=11)
    ax2 = fig.add_axes([0.72, 0.09, 0.27, 0.84])
    t = np.linspace(0, 2 * np.pi, 721)
    ax2.fill(bound(t) * np.cos(t), bound(t) * np.sin(t), color='#d3dae9')
    ax2.plot(bound(t) * np.cos(t), bound(t) * np.sin(t), color='#23408e', lw=1.5)
    ax2.plot(np.cos(t) / TAU, np.sin(t) / TAU, ':', color='#888888', lw=1.0)
    for k, q in enumerate([(2, 4), (0, 3), (1, 4), (0, 2), (1, 3)]):        # edge facing 36 + 72 k degrees
        a = np.pi / 5 + 2 * np.pi * k / 5
        ax2.text(0.72 * np.cos(a), 0.72 * np.sin(a), '(%d, %d)' % q, ha='center', va='center', fontsize=9.5, color='#a61e4d')
    ax2.set_aspect('equal'); ax2.set_xlim(-0.9, 0.9); ax2.set_ylim(-0.9, 0.9)
    ax2.set_xlabel('d c / d x', fontsize=11); ax2.set_ylabel('d c / d y', fontsize=11); ax2.grid(alpha=0.3)
    ax2.set_title('(c) admissible gradients of c', fontsize=11)
    fig.savefig('paint_limits.png', dpi=160); fig.savefig('paint_limits.pdf'); plt.close(fig)
