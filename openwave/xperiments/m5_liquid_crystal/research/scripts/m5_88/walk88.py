#!/usr/bin/env python3
"""The sum over the paths of one charge, in real time: boxes, starts, and what is read.

python3 walk88.py levels za=0.6 R=0.8 n=64 h=0.5 T=600     the lines of a random start beside a charge
python3 walk88.py turn b=0.04 h=0.25                        a charge at rest in a field along z

Units: hbar = c = m = 1, lengths in hbar/mc. h is the edge of a cell and the step in time.
"""

import ctypes as ct
import os
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))

import numpy as np
from scipy.special import erf

_C = None


def lib():
    global _C
    if _C is None:
        d = tempfile.mkdtemp(prefix="walk88_")
        so = os.path.join(d, "walk88.so")
        for more in (["-march=native", "-fopenmp"], ["-fopenmp"], []):
            a = ["cc", "-O3", "-ffast-math", *more, "-shared", "-fPIC", os.path.join(HERE, "walk88.c"), "-o", so, "-lm"]
            if subprocess.run(a, capture_output=True).returncode == 0:
                break
        else:
            sys.exit("no C compiler that can build walk88.c")
        _C = ct.CDLL(so)
        p, i, l, r = ct.c_void_p, ct.c_int, ct.c_long, ct.c_double
        _C.walk.argtypes = [i, p, p, p, p, p, p, r, r, i, l, l, p, p]
        _C.overlap.argtypes = [i, p, p, p]
        _C.spins.argtypes = [i, p, p]
        _C.shells.argtypes = [i, p, i, r, p]
        for f in (_C.walk, _C.overlap, _C.spins, _C.shells):
            f.restype = None
    return _C


ptr = lambda a: None if a is None else a.ctypes.data


class Box:
    """n^3 cells of edge h round the origin, which is a corner of eight cells"""

    def __init__(b, n, h, hands=1):
        assert n % 2 == 0
        b.n, b.h, b.t, b.hands = n, h, 0, hands
        b.x = (np.arange(n) - (n - 1) / 2) * h
        b.r = np.sqrt(b.x[:, None, None] ** 2 + b.x[None, :, None] ** 2 + b.x[None, None, :] ** 2)
        b.v = None
        b.ux = b.uy = np.ones((n, n), np.complex64)
        b.edge = None
        b.other = np.empty((4, n, n, n), np.complex64)

    def charge(b, za, R):
        """the field of a charge of the other sign at rest: Coulomb's, with the rms radius R"""
        b.v = (-za * erf(np.sqrt(1.5) * b.r / R) / b.r).astype(np.float32)

    def field(b, B):
        """a uniform field B (times the charge) along z: the phase of each step"""
        X, Y = np.meshgrid(b.x, b.x, indexing="ij")
        b.ux, b.uy = (np.exp(1j * b.h * B * a / 2).astype(np.complex64) for a in (-Y, X))

    def walls(b, width, rate):
        """the outer shell of this width takes the wave out, at a rate that grows from zero"""
        s = np.clip((b.r - b.x[-1] + width) / width, 0, 1)
        b.edge = np.exp(-rate * b.h * s**2).astype(np.float32)

    def go(b, psi, steps, cur=None, read=False):
        """so many steps; with `read` the mean over them of half of r x velocity, which is the area
        that the paths sweep in a unit of time; cur (3 n^3 floats) gets what goes over"""
        o = np.zeros(3) if read else None
        lib().walk(
            b.n, ptr(psi), ptr(b.other), ptr(b.v), ptr(b.ux), ptr(b.uy), ptr(b.edge), 1.0, b.h, b.hands, b.t, steps, ptr(o), ptr(cur)
        )
        b.t += steps
        return o * b.h / steps if read else None

    def overlap(b, a, c):
        """<a|c>, <a|mirror c>, <c|c>"""
        o = np.zeros(5)
        lib().overlap(b.n, ptr(a), ptr(c), ptr(o))
        return o[0] + 1j * o[1], o[2] + 1j * o[3], o[4]

    def spins(b, psi):
        """spin and norm"""
        o = np.zeros(4)
        lib().spins(b.n, ptr(psi), ptr(o))
        return o[:3], o[3]

    def shells(b, psi, bins, width):
        """the mean of the wave over shells of this width, [S1/2, P1/2, P3/2][spin][shell], and the norm"""
        o = np.zeros(13 * bins + 1)
        lib().shells(b.n, ptr(psi), bins, width / b.h, ptr(o))
        c = o[: 12 * bins].reshape(3, 2, bins, 2)
        return (c[..., 0] + 1j * c[..., 1]) / np.maximum(o[12 * bins : 13 * bins], 1), o[-1]

    def biot(b, j, points):
        """the magnetic field of the current j (in Heaviside's units) at these points"""
        o = []
        for q in points:
            X = [(q[i] - b.x).reshape([-1 if k == i else 1 for k in range(3)]) for i in range(3)]
            r3 = (X[0] ** 2 + X[1] ** 2 + X[2] ** 2) ** 1.5 * 4 * np.pi
            o.append([float(((j[k] * X[m] - j[m] * X[k]) / r3).sum()) for k, m in ((1, 2), (2, 0), (0, 1))])
        return np.array(o)

    def waves(b):
        k = 2 * np.pi * np.fft.fftfreq(b.n, b.h)
        return np.meshgrid(k, k, k, indexing="ij")

    def noise(b, seed, size, longest):
        """random numbers in every cell, hand and spin, without waves shorter than `longest`, near the origin"""
        r = np.random.default_rng([88, seed])
        k = b.waves()
        cut = np.exp(-(k[0] ** 2 + k[1] ** 2 + k[2] ** 2) * longest**2 / 8)
        psi = np.empty((4, b.n, b.n, b.n), np.complex64)
        for i in range(4):
            a = r.normal(size=(b.n,) * 3) + 1j * r.normal(size=(b.n,) * 3)
            psi[i] = np.fft.ifftn(np.fft.fftn(a) * cut) * np.exp(-b.r / size)
        return psi / np.sqrt((abs(psi) ** 2).sum())

    def rest(b, spin, width):
        """a charge at rest, spread as a Gaussian, with its spin along `spin`, the same in both hands:
        then no part of it goes anywhere, and there is no current"""
        s = np.array(spin, float) / np.linalg.norm(spin)
        u = np.array([1 + s[2], s[0] + 1j * s[1]]) if s[2] > -0.9 else np.array([0, 1])
        g = np.exp(-b.r**2 / (4 * width**2))
        psi = np.stack([a * g for a in (*u, *u)]).astype(np.complex64)
        return psi / np.sqrt((abs(psi) ** 2).sum())


def inertia(h):
    """(E^2 - m^2)/p^2 for long waves of the free walk; m = 1 is exact (README)"""
    return h / np.tan(h)


def band(c, dt, lo, hi):
    """signals c[i](t) as seen in one band of frequencies: turned to its middle, smoothed and thinned.
    Returns them and the time between two of them"""
    mid, half = (lo + hi) / 2, (hi - lo) / 2
    every = max(1, int(np.pi / (2.5 * half * dt)))
    t = np.arange(c.shape[1]) * dt
    w = np.hanning(4 * every + 3)[1:-1]
    return np.array([np.convolve(x * np.exp(1j * mid * t), w / w.sum(), "valid")[::every] for x in c]), every * dt


def lines(f, step, lo, hi, least=0.02):
    """the frequencies E that stand in signals f[i](t) = sum a_i exp(-i E t) of the band: matrix pencil.
    Returns E, the sizes a[line][i] at the first time, and how fast each line falls off; no line that
    is smaller than `least` times the largest"""
    mid, n = (lo + hi) / 2, f.shape[1]
    Y = np.concatenate([np.lib.stride_tricks.sliding_window_view(x, n // 2 + 1) for x in f])
    _, s, V = np.linalg.svd(Y.conj().T @ Y)  # the squares, so that many signals cost no more than one
    V = V[: max(1, int((s > 1e-9 * s[0]).sum()))].T
    z = np.linalg.eigvals(np.linalg.lstsq(V[:-1], V[1:], rcond=None)[0])
    A = np.exp(np.outer(np.arange(n), np.log(z + 0j)))
    a = np.linalg.lstsq(A, f.T, rcond=None)[0]
    E, g, size = mid - np.angle(z) / step, -np.log(abs(z)) / step, np.sqrt((abs(a) ** 2).sum(1))
    i = (E > lo) & (E < hi) & (size > least * size.max())
    o = np.argsort(E[i])
    return E[i][o], a[i][o], g[i][o]


def main():
    P = dict(za=0.6, R=0.8, n=64, h=0.5, T=600.0, b=0.04, seed=1, size=3.0, longest=2.0)
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    for x in sys.argv[2:]:
        k, v = x.split("=")
        P[k] = type(P[k])(v)
    import time

    t0 = time.time()
    if what == "levels":
        import dirac88

        b = Box(P["n"], P["h"])
        b.charge(P["za"], P["R"])
        b.walls(5.0, 0.5)
        a = b.noise(P["seed"], P["size"], P["longest"])
        psi, c = a.copy(), []
        for _ in range(int(P["T"] / P["h"] / 2)):
            c.append(b.overlap(a, psi))
            b.go(psi, 2)
        c = np.array(c)
        late = int(60 / (2 * P["h"]))
        print("%.0f s; what is left of the start: %.4f" % (time.time() - t0, c[-1, 2].real))
        for name, s in (("even", 1), ("odd", -1)):
            E, A, g = lines((c[late:, 0] + s * c[late:, 1]) / 2, 2 * P["h"], 0.5, 1.0)
            print(name, [(round(float(e), 5), round(float(x), 5), round(float(y), 5)) for e, x, y in zip(E, A, g)])
        print({k: round(dirac88.level(P["za"], P["R"], *v), 5) for k, v in dirac88.STATES.items()})
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
