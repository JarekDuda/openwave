"""Dirac's equation for one charge Z at rest, spread as a Gaussian of rms radius R (units of
hbar/mc), as two radial equations: what the runs with half-turn steps are compared with.

level(za, R, n, l, j) returns E/mc^2; za = Z alpha. For a point charge (R = 0) it can be compared
with Sommerfeld's formula, sommerfeld(za, n, j).
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf

STATES = {
    "S": [(1, 0, 0.5), (2, 0, 0.5), (3, 0, 0.5)],
    "P1/2": [(2, 1, 0.5), (3, 1, 0.5)],
    "P3/2": [(2, 1, 1.5), (3, 1, 1.5)],
}


def sommerfeld(za, n, j):
    g = np.sqrt((j + 0.5) ** 2 - za**2)
    return 1 / np.sqrt(1 + (za / (n - j - 0.5 + g)) ** 2)


def potential(r, za, R):
    if R == 0:
        return -za / r
    x = np.sqrt(1.5) * r / R
    return -za * (2 * np.sqrt(1.5 / np.pi) / R if x < 1e-4 else erf(x) / r)


def _ends(E, za, R, kap, rm, far):
    """the solution from the inside and the one from far away, each up to rm: two pairs g, f"""

    def f(r, y):
        V = potential(r, za, R)
        return [-kap / r * y[0] + (E + 1 - V) * y[1], kap / r * y[1] - (E - 1 - V) * y[0]]

    r0 = 1e-4 * R or 1e-5
    V0 = potential(r0, za, R)
    if R == 0:
        g = np.sqrt(kap * kap - za * za)
        y0 = [r0**g, (g + kap) / za * r0**g]
    elif kap < 0:
        y0 = [r0 ** (-kap), -(E - 1 - V0) / (1 - 2 * kap) * r0 ** (1 - kap)]
    else:
        y0 = [(E + 1 - V0) / (1 + 2 * kap) * r0 ** (1 + kap), r0**kap]
    y0 = np.array(y0) / np.hypot(*y0)
    y1 = np.array([1.0, -np.sqrt((1 - E) / (1 + E))]) * 1e-20
    a = solve_ivp(f, (r0, rm), y0, rtol=1e-10, atol=1e-14, method="DOP853").y
    b = solve_ivp(f, (far, rm), y1, rtol=1e-10, atol=1e-40, method="DOP853").y
    return a, b


def _miss(E, *way):
    """zero where the two fit together: their Wronskian at rm"""
    a, b = (y[:, -1] for y in _ends(E, *way))
    return (a[0] * b[1] - a[1] * b[0]) / np.hypot(*a) / np.hypot(*b)


@lru_cache
def level(za, R, n, l, j):
    """a spread charge pulls less than a point, so the level lies above Sommerfeld's; the number of
    zeros of the large part says that it is the level asked for"""
    kap = -(l + 1) if j > l else l
    way = (za, R, kap, max(0.6 * n * n / za, 2 * R + 0.3), 28 * n / za)
    low = sommerfeld(za, n, j)
    E = np.linspace(low - 1e-7, 1 - 0.2 * (1 - low), 40)
    v = [_miss(x, *way) for x in E]
    for i in range(len(E) - 1):
        if v[i] * v[i + 1] < 0:
            e = brentq(_miss, E[i], E[i + 1], args=way, xtol=1e-10)
            zeros = sum(int((y[0, 1:] * y[0, :-1] < 0).sum()) for y in _ends(e, *way))
            if zeros == n - l - 1:
                return e
    raise ValueError("no level found")
