#!/usr/bin/env python3
"""check88.py - the programs of plan M5.88 against other routes to the same numbers (about a minute)"""

import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from scipy.linalg import expm

import dirac88
import record88
import walk88

BAD = 0
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def line(what, ok, note):
    global BAD
    BAD += not ok
    print("%s  %s: %s" % ("PASS" if ok else "FAIL", what, note), flush=True)


def slow(b, psi, t):
    """one step written as the sentences of the plan say it, with matrices, cell by cell in numpy"""
    h, n = b.h, b.n
    clock = np.array([[np.cos(h / 2), -1j * np.sin(h / 2)], [-1j * np.sin(h / 2), np.cos(h / 2)]])
    psi = np.einsum("ab,bsxyz->asxyz", clock, psi)
    V = np.zeros((n, n, n)) if b.v is None else b.v.astype(float)
    for j in (0, 1, 2) if t % 2 == 0 else (2, 1, 0):
        psi = psi * np.exp(-1j * V * h / 6)
        new = np.zeros_like(psi)
        for hand in (0, 1):
            for way in (1, -1):
                half = (np.eye(2) + (way if hand == 0 else -way) * SIGMA[j]) / 2  # a half turn with each turn of the step
                w = np.einsum("ab,bxyz->axyz", half, psi[hand])
                u = {0: b.ux[:, :, None], 1: b.uy[:, :, None], 2: np.ones((n, n, 1))}[j]
                w = np.roll(w * u if way == 1 else w, way, axis=1 + j)
                if way == -1:
                    w = w * np.conj(u)
                w[(slice(None),) * (1 + j) + (0 if way == 1 else -1,)] = 0
                new[hand] += w
        psi = new * np.exp(-1j * V * h / 6)
    return np.einsum("ab,bsxyz->asxyz", clock, psi)


def main():
    rng = np.random.default_rng(88)

    # the step
    b = walk88.Box(8, 0.4)
    b.charge(0.5, 1.2)
    b.field(0.3)
    psi = (rng.normal(size=(4, 8, 8, 8)) + 1j * rng.normal(size=(4, 8, 8, 8))).astype(np.complex64).reshape(4, 8, 8, 8)
    a = psi.reshape(2, 2, 8, 8, 8).astype(complex)
    for t in range(3):
        a = slow(b, a, t)
    q = psi.copy()
    b.go(q, 3)
    d = abs(q.reshape(a.shape) - a).max()
    line("three steps in C against the same with matrices", d < 1e-5, "largest difference %.1e" % d)
    b = walk88.Box(48, 0.5)
    b.charge(0.5, 1.2)
    b.field(0.1)
    p = b.noise(1, 0.8, 2.0)
    for _ in range(4):
        b.go(p, 1)
    m = b.spins(p)[1]
    line("nothing is lost away from the walls", abs(m - 1) < 1e-5, "%.6f after four steps" % m)

    # the free wave: rest rate and inertia, in three directions, from the eigenvalues of two steps
    for h in (0.5, 0.4):
        o = []
        for way in ((1, 0, 0), (1, 1, 0), (1, 1, 1)):
            k = 0.05 * np.array(way) / np.linalg.norm(way)
            E = []
            for k1 in (0 * k, k):
                tick = expm(-0.5j * h * np.kron([[0, 1], [1, 0]], np.eye(2)))
                s = [expm(-1j * h * k1[j] * np.kron(np.diag([1, -1]), SIGMA[j])) for j in range(3)]
                U = tick @ s[2] @ s[1] @ s[0] @ tick
                U2 = tick @ s[0] @ s[1] @ s[2] @ tick @ U
                E.append(np.sort(abs(np.angle(np.linalg.eigvals(U2))))[-1] / (2 * h))
            o.append((E[0], (E[1] ** 2 - E[0] ** 2) / 0.05**2))
        o = np.array(o)
        ok = abs(o[:, 0] - 1).max() < 1e-9 and abs(o[:, 1] - walk88.inertia(h)).max() < 2e-3
        line("free wave on cells of %.1f: rate at rest 1, inertia the same in all directions" % h, ok, "%.6f; %s, h cot h = %.5f" % (o[0, 0], " ".join("%.5f" % x for x in o[:, 1]), walk88.inertia(h)))

    # the same read from the program: how fast a slow packet goes
    b = walk88.Box(144, 0.5)
    k, c = 0.2, walk88.inertia(0.5)
    wave = np.exp(-b.r**2 / 400) * np.exp(1j * k * b.x)
    a = np.arctan2(1, c**0.5 * k)
    psi = np.stack([np.cos(a / 2) * wave, 0 * wave, np.sin(a / 2) * wave, 0 * wave]).astype(np.complex64)
    middle = lambda: (abs(psi) ** 2 * b.x).sum() / (abs(psi) ** 2).sum()
    z0 = middle()
    b.go(psi, 25)  # two periods of the swing
    v, want = (middle() - z0) / 12.5, c * k / np.sqrt(1 + c * k * k)
    line("speed of a slow packet: inertia times momentum over energy", abs(v / want - 1) < 0.03, "%.4f, %.4f" % (v, want))

    # Coulomb's field
    b = walk88.Box(120, 0.2)
    b.charge(0.5, 1.3)
    lap = -6 * b.v.astype(float)
    for i in range(3):
        lap += np.roll(b.v, 1, i) + np.roll(b.v, -1, i)
    rho = lap[1:-1, 1:-1, 1:-1] / 0.2**2 / (4 * np.pi * 0.5) * 0.2**3
    r2 = b.r[1:-1, 1:-1, 1:-1] ** 2
    near = r2 < 6**2
    line("the charge at rest: how much, and its size", abs(rho[near].sum() - 1) < 0.01 and abs(np.sqrt((rho * r2)[near].sum()) - 1.3) < 0.03, "%.4f, rms radius %.3f" % (rho[near].sum(), np.sqrt((rho * r2)[near].sum())))

    # the uniform field
    b = walk88.Box(16, 0.5)
    b.field(0.07)
    f = b.ux[:-1, :-1] * b.uy[1:, :-1] * np.conj(b.ux[:-1, 1:]) * np.conj(b.uy[:-1, :-1])
    line("the phase round every face is the field through it", abs(np.angle(f) - 0.07 * 0.25).max() < 1e-6, "%.6f" % np.angle(f).mean())

    # Dirac's equation
    x = [abs(dirac88.level(0.5, 0.0, *s) - dirac88.sommerfeld(0.5, s[0], s[2])) for v in dirac88.STATES.values() for s in v]
    line("seven levels of a point charge against Sommerfeld's formula", max(x) < 1e-7, "largest difference %.1e" % max(x))
    za, R = 0.02, 1.0
    d = dirac88.level(za, R, 1, 0, 0.5) - dirac88.level(za, 0.0, 1, 0, 0.5)
    line("a spread charge: first order 2/3 (Z alpha)^4 R^2", abs(d / (2 / 3 * za**4 * R**2) - 1) < 0.05, "%.3f of it" % (d / (2 / 3 * za**4 * R**2)))

    # the lines of a signal
    t = np.arange(1200.0)
    E, A = np.array([0.8772, 0.9610, 0.9618, 0.9811]), np.array([1, 0.3, 0.2, 0.1])
    s = (A * np.exp(-1j * np.outer(t, E))).sum(1) + 0.5 * np.exp(1.2j * t) + 1e-4 * rng.normal(size=len(t))
    c = np.array([s, (A * [0, 1, -1, 1] * np.exp(-1j * np.outer(t, E))).sum(1)])
    f, step = walk88.band(c, 1.0, 0.6, 1.0)
    e, a, g = walk88.lines(f, step, 0.6, 1.0)
    line("four lines put into a signal come out", len(e) == 4 and abs(e - E).max() < 1e-4, " ".join("%.5f" % x for x in e))

    # the shells and the shapes
    b = walk88.Box(40, 0.5)
    X = [b.x[:, None, None], b.x[None, :, None], b.x[None, None, :]]
    r = b.r
    up, lo = (1 - r / 3) * np.exp(-r / 4), np.exp(-r / 3)
    one = [np.stack([up, 0 * r, up, 0 * r]), np.stack([0 * r, lo, 0 * r, -lo]), np.stack([(X[0] + 1j * X[1]) / r * lo, 0 * r, (X[0] + 1j * X[1]) / r * lo, 0 * r])]
    o = np.array([abs(b.shells(w.astype(np.complex64), 15, 1.0)[0]).max(2) for w in one])
    alone = all((o[i][j] < 1e-6 * o[i].max()).all() for i in range(3) for j in range(3) if i != j)
    line("each kind of wave is seen in its own shells", alone and o[0][0][0] > 0.5 and o[1][1][1] > 0.5 and o[2][2][0] > 0.5, " ".join("%.3f" % o[i][i].max() for i in range(3)))
    w, m = b.shells((one[0] * np.exp(0.7j)).astype(np.complex64), 15, 1.0)
    q = record88.nodes(w[0], 12)
    line("a wave with one change of sign", q[0] == 1 and q[1] < 1e-6, "%d, %.0e" % q)
    q = record88.nodes(w[0] * np.exp(0.3j * np.arange(15)), 12)
    line("a wave that runs outwards has not one phase", q[1] > 0.1, "%.2f" % q[1])

    # the area that the paths sweep, and the field of their current
    b = walk88.Box(40, 0.5)
    n = np.array([2, -1, 2]) / 3
    p = b.rest(n, 2.0)
    first = b.go(p, 1, None, read=True)
    b.go(p, 2)
    j = np.zeros((3, 40, 40, 40), np.float32)
    a = b.go(p, 1, j, read=True)
    same = 0.5 * np.array([(X[1] * j[2] - X[2] * j[1]).sum(), (X[2] * j[0] - X[0] * j[2]).sum(), (X[0] * j[1] - X[1] * j[0]).sum()])
    ok = abs(first).max() < 1e-6 and abs(a - same).max() < 1e-5 and a @ n > 0.3 and np.linalg.norm(a - n * (a @ n)) < 0.05
    line("area swept: none at the start, then along the spin, and half of r x current", ok, "%.0e; %.4f along, %.4f across; off by %.0e" % (abs(first).max(), a @ n, np.linalg.norm(a - n * (a @ n)), abs(a - same).max()))
    b = walk88.Box(48, 0.5)
    j = np.zeros((3, 48, 48, 48))
    ring = np.exp(-b.r**2 / 2)
    X = [b.x[:, None, None], b.x[None, :, None], b.x[None, None, :]]
    j[0], j[1] = -X[1] * ring, X[0] * ring
    mu = 0.5 * (X[0] * j[1] - X[1] * j[0]).sum()
    f = b.biot(j, [(0, 0, 20.0), (20.0, 0, 0)])
    want = mu / (4 * np.pi * 20**3) * np.array([2, -1])
    line("field of a ring of current far away: a dipole", abs(f[:, 2] / want - 1).max() < 0.02 and abs(f[:, :2]).max() < 1e-6 * abs(want).max(), "%.4f and %.4f of it" % tuple(f[:, 2] / want))

    # both hands along the spin: no charge stays at rest
    o = []
    for hands in (1, 0):
        b = walk88.Box(88, 0.5, hands)
        p = b.rest([0, 0, 1], 2.0)
        b.go(p, 24)
        o.append(((abs(p) ** 2 * b.r**2).sum() / (abs(p) ** 2).sum() - 12) / 12**2)
    line("growth of r^2 over (ct)^2: at least 1 when both hands go along the spin", o[0] < 0.3 and o[1] > 0.98, "%.3f; with half turns %.3f" % (o[1], o[0]))

    # what the integer draws
    J = record88.jobs(5)
    za, R = record88.draw(5)
    ok = za != record88.draw(6)[0] and J["O"]["levels_5.json"]["za"] == za and J["O"]["levels_4.json"]["R"] == R and len({P.get("seed") for g in J.values() for P in g.values() if "seed" in P}) == 3
    line("the integer draws the charge and the starts", ok, "%.3f, %.2f" % (za, R))
    print("%d lines outside" % BAD)
    return BAD == 0


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
