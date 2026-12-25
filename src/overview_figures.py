"""Two illustrations; the first one opens the README. They are not figures of the paper and show no experimental result.

    python -B src/overview_figures.py

writes results/figures/overview_sampling.png (samples of a simple law are moved to a complex target law) and
results/figures/overview_particles.png (interacting particles, whose velocities are recomputed at every step, and
BKT, whose velocity field is fixed in advance). In the second one the motion across the barrier is computed with BKT
for a one-dimensional double well with finite-difference eigenpairs; the second coordinate is schematic, and both
panels show the same particles at the same time. The lettering uses Noto Sans CJK if it is installed."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from PIL import Image, ImageChops, ImageDraw, ImageFilter, ImageFont
from scipy.linalg import eigh_tridiagonal
from scipy.special import ndtri
from scipy.stats import qmc

FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'figures')
DPI, WIDTH, BG = 200, 10.8, '#0b1022'
TERRAIN = LinearSegmentedColormap.from_list('terrain', ['#16305c', '#2a5590', '#5a559f', '#9a5a97', '#cf8674'])


# Drawing

def canvas(height):
    fig = plt.figure(figsize=(WIDTH, height), dpi=DPI, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set(xlim=(0, WIDTH), ylim=(0, height)); ax.axis('off')
    return fig, ax


def render(fig, radii=(3, 14), gains=(.28, .24)):
    """Image of the figure with a soft glow."""
    fig.canvas.draw()
    im = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert('RGB')
    plt.close(fig)
    small = im.resize((im.width // 4, im.height // 4), Image.BILINEAR)
    for radius, gain in zip(radii, gains):
        glow = small.filter(ImageFilter.GaussianBlur(radius)).point(lambda v, gain=gain: int(v * gain))
        im = ImageChops.screen(im, glow.resize(im.size, Image.BICUBIC))
    return im


def text(im, x, y, label, size, color, bold=False):
    """Centred label; x and y in inches from the top left corner, size in pixels."""
    try:
        path = font_manager.findfont(font_manager.FontProperties(family='Noto Sans CJK JP', weight='bold' if bold else 'normal'),
                                     fallback_to_default=False)
    except ValueError:
        path, size = font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans', weight='bold' if bold else 'normal')), int(.84 * size)
    ImageDraw.Draw(im).text((x * DPI, y * DPI), label, font=ImageFont.truetype(path, size), fill=color, anchor='mm')


def projector(cx, cy, scale, azimuth, elevation, zscale, distance):
    a, e = np.deg2rad(azimuth), np.deg2rad(elevation)

    def project(x, y, z):
        u, v, w = x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a), z * zscale
        depth = v * np.cos(e) - w * np.sin(e); up = v * np.sin(e) + w * np.cos(e)
        s = scale * distance / (distance + depth)
        return cx + u * s, cy + up * s, depth
    return project


def surface(ax, project, height, xs, ys, top, fade=None):
    x, y = np.meshgrid(xs, ys); z = height(x, y); u, v, depth = project(x, y, z)
    cells = lambda a: np.stack([a[:-1, :-1], a[:-1, 1:], a[1:, 1:], a[1:, :-1]], -1).reshape(-1, 4)
    gy, gx = np.gradient(z, ys, xs)
    shade = cells((1 + .5 * gx - .35 * gy) / np.sqrt(1 + gx ** 2 + gy ** 2)).mean(1)
    level = cells(z).mean(1) / top
    face = TERRAIN(np.clip(level, 0, 1))[:, :3] * (.5 + .45 * np.clip(shade, 0, 1.4))[:, None]
    edge = .72 * face + .28 * TERRAIN(np.clip(level + .2, 0, 1))[:, :3]
    if fade is not None:
        w = cells(fade(x, y)).mean(1)[:, None]; bg = np.array(to_rgb(BG))
        face, edge = w * face + (1 - w) * bg, w * edge + (1 - w) * bg
    order = np.argsort(-cells(depth).mean(1))
    ax.add_collection(PolyCollection(np.stack([cells(u), cells(v)], -1)[order], facecolors=np.clip(face[order], 0, 1),
                                     edgecolors=np.clip(edge[order], 0, 1), linewidths=.4))


# Particles

def bkt_double_well(potential, beta, particles, s_end=7., n_times=1401, modes=40, substeps=20):
    """BKT in one dimension for the density exp(-beta * potential) on a grid, from N(-1, 0.2^2)."""
    g = np.linspace(-1.9, 1.9, 761); dx = g[1] - g[0]
    pi = np.exp(-beta * potential(g)); pi /= pi.sum() * dx
    mid = np.sqrt(pi[1:] * pi[:-1]); diag = np.zeros(len(g)); diag[1:] += mid; diag[:-1] += mid
    lam, psi = eigh_tridiagonal(diag / pi / dx ** 2, -mid / np.sqrt(pi[1:] * pi[:-1]) / dx ** 2, select='i', select_range=(0, modes - 1))
    phi = psi / np.sqrt(pi)[:, None] / np.sqrt(dx); phi *= np.sign(phi[-1]); phi[:, 0] = 1
    source = -1 + .2 * ndtri((np.arange(4000) + .5) / 4000)
    coef = np.array([np.interp(source, g, phi[:, k]).mean() for k in range(modes)])
    times = np.linspace(0, s_end, n_times) / lam[1]
    field = [np.clip(-np.gradient(np.log(np.maximum(phi @ (np.exp(-lam * t) * coef), 1e-4)), dx), -25, 25) for t in times]
    x = -1 + .2 * ndtri((np.arange(particles) + .5) / particles); path = [x]
    for i in range(n_times - 1):
        h = (times[i + 1] - times[i]) / substeps
        for j in range(substeps):
            x = x + h * np.interp(x, g, (1 - j / substeps) * field[i] + j / substeps * field[i + 1])
        path.append(x)
    return times, times * lam[1], np.array(path)


def mixture_flow(x, m0, s0, means, sds, weights, steps):
    """Flow along the straight interpolation from N(m0, s0^2) to a Gaussian mixture."""
    def velocity(x, t):
        var = (1 - t) ** 2 * s0 ** 2 + t ** 2 * sds ** 2
        d = x[:, None] - ((1 - t) * m0 + t * means)
        logp = np.log(weights) - .5 * (d ** 2).sum(-1) / var - .5 * x.shape[1] * np.log(var)
        p = np.exp(logp - logp.max(1, keepdims=True)); p /= p.sum(1, keepdims=True)
        return (p[..., None] * (means - m0 + ((t * sds ** 2 - (1 - t) * s0 ** 2) / var)[:, None] * d)).sum(1)
    path, h = [x], .995 / steps
    for i in range(steps):
        x = x + h * velocity(x + h / 2 * velocity(x, i * h), i * h + h / 2)
        path.append(x)
    return np.array(path)


# Figures

def overview_particles(n=26):
    height = lambda x, y: .95 * (x ** 2 - 1) ** 2 + .34 * y ** 2
    times, s, x = bkt_double_well(lambda g: height(g, 0), 2.2, n)
    y0 = np.clip(ndtri(qmc.Sobol(1, seed=8).random(32)[:n, 0]), -1.25, 1.25)
    y = np.sqrt(.40 ** 2 + (.24 ** 2 - .40 ** 2) * np.exp(-2.4 * times))[:, None] * y0
    now = int(np.searchsorted(s, .85))
    fig, ax = canvas(5.3)
    for cx, interacting in ((2.72, True), (8.08, False)):
        project = projector(cx, 2.02, 1.42, -9, 37, .9, 9.)
        surface(ax, project, height, np.linspace(-1.42, 1.42, 64), np.linspace(-.95, .95, 44), 1.25)
        p = np.stack(project(x, y, height(x, y) + .035)[:2], -1)
        if interacting:
            a, b = x[now], y[now]; z = height(a, b)
            d = np.hypot(a[:, None] - a, b[:, None] - b); rank = np.argsort(np.argsort(d, 1), 1)
            i, j = np.triu_indices(n, 1)
            keep = (np.minimum(rank[i, j], rank[j, i]) <= 4) | (np.random.default_rng(1).random(len(i)) < .16)
            i, j = i[keep], j[keep]; t = np.linspace(0, 1, 40)[:, None]
            arc = 4 * t * (1 - t) * (.06 + .30 * d[i, j] ** 1.3)
            links = np.stack(project(a[i] + t * (a[j] - a[i]), b[i] + t * (b[j] - b[i]), z[i] + t * (z[j] - z[i]) + .035 + arc)[:2], -1)
            ax.add_collection(LineCollection(links.transpose(1, 0, 2), colors=(1, .82, .55, .5), linewidths=1.2, zorder=3))
        else:
            for k in range(n):
                ax.plot(*p[now:, k].T, c='#a9f1ea', lw=1.5, alpha=.45, zorder=3)
                ax.plot(*p[:now + 1, k].T, c='#a9f1ea', lw=2.3, alpha=.95, zorder=4, solid_capstyle='round')
        ax.scatter(*p[now].T, s=209, c=BG, alpha=.55, lw=0, zorder=6)
        ax.scatter(*p[now].T, s=95, c='#ffd08a' if interacting else '#d9fffa', lw=0, zorder=7)
    im = render(fig)
    text(im, 2.72, .5, 'Interacting particles', 90, '#ffd9a6', True); text(im, 8.08, .5, 'BKT', 98, '#b9f5ee', True)
    text(im, 2.72, 4.82, 'Recomputed at every step', 74, '#e4e6ef'); text(im, 8.08, 4.82, 'Precomputed, independent', 74, '#e4e6ef')
    im.save(os.path.join(FIG, 'overview_particles.png'))


def overview_sampling(n=420, shown=36, steps=140):
    rng = np.random.default_rng(12)
    peaks = np.array([[.95, .55, 1.0, .30], [1.75, -.45, 1.75, .30], [2.55, .62, 1.4, .27], [3.05, -.62, .85, .24]])  # x, y, height, sd
    source = np.array([-2.3, 0, 1.15, .48])

    def height(x, y):
        return sum(h * np.exp(-((x - a) ** 2 + (y - b) ** 2) / (2 * s ** 2)) for a, b, h, s in (source, *peaks))

    def fade(x, y):
        edge = lambda u, lo, hi: np.clip(np.minimum(u - lo, hi - u) / .75, 0, 1)
        w = edge(x, -3.95, 4.15) * edge(y, -1.9, 1.9); return w * w * (3 - 2 * w)

    azimuth, elevation, zscale = -3, 33, 1.05

    def facing(q, h=1e-3):
        """Points on the side of the hills that faces the viewer."""
        gx = zscale * (height(q[:, 0] + h, q[:, 1]) - height(q[:, 0] - h, q[:, 1])) / (2 * h)
        gy = zscale * (height(q[:, 0], q[:, 1] + h) - height(q[:, 0], q[:, 1] - h)) / (2 * h)
        a, e = np.deg2rad(azimuth), np.deg2rad(elevation)
        return (gx * np.sin(a) + gy * np.cos(a)) * np.cos(e) + np.sin(e) > 0

    fig, ax = canvas(5.6)
    project = projector(5.3, 2.45, 1.32, azimuth, elevation, zscale, 12)
    surface(ax, project, height, np.linspace(-3.95, 4.15, 170), np.linspace(-1.9, 1.9, 84), 1.75, fade)
    r = np.sqrt(-2 * np.log(1 - rng.random(n) * .93)); angle = 2 * np.pi * rng.random(n)
    start = source[:2] + source[3] * np.c_[r * np.cos(angle), r * np.sin(angle)]
    mass = peaks[:, 2] * peaks[:, 3] ** 2
    q = mixture_flow(start, source[:2], source[3], peaks[:, :2], peaks[:, 3], mass / mass.sum(), steps)
    t = np.linspace(0, 1, steps + 1)[:, None]
    z = (1 - t) * height(*q[0].T) + t * height(*q[-1].T) + .03 + 3.8 * t * (1 - t) * (.7 + .3 * rng.random(n))
    p = np.stack(project(q[..., 0], q[..., 1], z)[:2], -1)
    cmap = LinearSegmentedColormap.from_list('path', ['#8fd8ee', '#b9b2e6', '#f6cf9a'])
    u = np.linspace(0, 1, steps); colors = cmap(u); colors[:, 3] = .30 + .45 * u ** .6
    for k in range(shown):
        ax.add_collection(LineCollection(np.stack([p[:-1, k], p[1:, k]], 1), colors=colors, linewidths=1.5 * (.5 + .7 * u), capstyle='butt', zorder=3))
    u = rng.uniform(.18, .82, shown)
    ax.scatter(*p[(u * steps).astype(int), np.arange(shown)].T, s=26, c=cmap(u), lw=0, zorder=5)
    ax.scatter(*p[0][facing(q[0])].T, s=16, c='#a5e4f3', lw=0, zorder=4)
    ax.scatter(*p[-1][facing(q[-1])].T, s=16, c='#ffe0b0', lw=0, zorder=4)
    im = render(fig)
    text(im, project(source[0], 0, 0)[0], 5.08, 'Simple distribution', 74, '#c8ecf5')
    text(im, project(2.05, 0, 0)[0], 5.08, 'Complex distribution', 74, '#ffe2bb')
    im.save(os.path.join(FIG, 'overview_sampling.png'))


if __name__ == '__main__':
    overview_sampling()
    overview_particles()
