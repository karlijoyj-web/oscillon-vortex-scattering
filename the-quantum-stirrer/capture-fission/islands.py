"""Measure scalar-energy islands in a periodic cell, including ones that cross a seam."""
import numpy as np
from scipy import ndimage


def wrap(delta, length):
    return (delta + length / 2) % length - length / 2


def distance(a, b, length):
    return np.hypot(wrap(a.real - b.real, length), wrap(a.imag - b.imag, length))


def centers(smoothed, threshold, axis, dx):
    mask = smoothed > threshold
    labels, count = ndimage.label(mask)
    if not count:
        return []
    parent = np.arange(count + 1)

    def root(k):
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for a, b in ((labels[0], labels[-1]), (labels[:, 0], labels[:, -1])):
        joined = (a != 0) & (b != 0) & (a != b)
        for first, second in zip(a[joined], b[joined]):
            parent[root(first)] = root(second)
    iy, ix = mask.nonzero()
    ids = np.array([root(k) for k in range(count + 1)])[labels[iy, ix]]
    weights = smoothed[iy, ix]
    length = len(axis) * dx
    sites = []
    for k in np.unique(ids):
        selected = ids == k
        w = weights[selected]
        if w.sum() * dx**2 <= 2:
            continue
        x, y = axis[ix[selected]], axis[iy[selected]]
        cx = x[0] + np.average(wrap(x - x[0], length), weights=w)
        cy = y[0] + np.average(wrap(y - y[0], length), weights=w)
        sites.append(complex(wrap(cx, length), wrap(cy, length)))
    return sites


def patch(energy, axis, sites, which, dx):
    length = len(axis) * dx
    site = sites[which]
    x = wrap(axis - site.real, length)
    y = wrap(axis - site.imag, length)
    ix, iy = np.flatnonzero(abs(x) < 24), np.flatnonzero(abs(y) < 24)
    rx, ry = np.broadcast_arrays(x[ix][None, :], y[iy][:, None])
    radii = rx**2 + ry**2
    mask = radii < 24**2
    for j, other in enumerate(sites):
        if j != which:
            other_r2 = wrap(axis[ix] - other.real, length)[None, :]**2
            other_r2 = other_r2 + wrap(axis[iy] - other.imag, length)[:, None]**2
            mask &= (radii < other_r2) | ((radii == other_r2) & (which < j))
    py, px = mask.nonzero()
    iy, ix = iy[py], ix[px]
    return iy, ix, rx[py, px] + 1j * ry[py, px], energy[iy, ix]


def measure(energy, f, p, axis, dx):
    length = len(axis) * dx
    width = 2 * round(2.5 / dx) + 1
    smooth = ndimage.uniform_filter(energy, size=width, mode="wrap")
    seeds = centers(smooth, .05, axis, dx)
    sites = []
    for i, seed in enumerate(seeds):
        _, _, z, e = patch(energy, axis, seeds, i, dx)
        offset = np.average(z, weights=e)
        sites.append(complex(wrap(seed.real + offset.real, length),
                             wrap(seed.imag + offset.imag, length)))
    lumps = []
    for i, site in enumerate(sites):
        iy, ix, z, e = patch(energy, axis, sites, i, dx)
        total = e.sum() * dx**2
        if total < 8:
            continue
        n = len(f)
        gx = (f[iy, (ix + 1) % n] - f[iy, (ix - 1) % n]) / (2 * dx)
        gy = (f[(iy + 1) % n, ix] - f[(iy - 1) % n, ix]) / (2 * dx)
        momentum = -p[iy, ix] * (gx + 1j * gy)
        velocity = momentum.sum() * dx**2 / total
        spin = (z.conj() * momentum).imag.sum() * dx**2
        quad = abs((e * z**2).sum()) / (e * abs(z)**2).sum()
        lumps.append(dict(x=site.real, y=site.imag, E=total,
                          tight=e[abs(z) < 12].sum() * dx**2 / total,
                          L=spin, alpha=quad, vx=velocity.real, vy=velocity.imag))
    lumps.sort(key=lambda x: -x["E"])
    return lumps, len(centers(smooth, .03, axis, dx)), len(centers(smooth, .08, axis, dx))
