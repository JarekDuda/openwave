#!/usr/bin/env python3
"""record88.py expect SEED                what the integer draws, and what is expected of it
record88.py run SEED OUT [group ...]   the runs of plan M5.88, files into OUT
record88.py read OUT [--json FILE]     the bars of the plan applied to these files

O  the lines that stand beside a charge of the other sign, from a start of random numbers
M  a charge at rest: what the paths sweep, the field of their current, and its turn in a field
J  two copies turned against each other by 360 degrees
K  the same steps, but both hands go along the spin: no charge at rest

The integer draws the strength and the size of the charge at rest and every number of the starts of O
and K. A file that is there is not made again. With a record of a group missing, cut short, made for
another integer or not readable the group is NOT RUN.
Exit code of `read`: 0 only if every group is MET."""

import json
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

import dirac88
import walk88

LEVELS = dict(what="levels", h=0.5, n=200, T=1200.0, wall=6.0, rate=0.5, size=12.0, longest=2.5, shells=40, lo=0.6, hi=1.0, hands=1)
STILL = dict(what="still", h=0.5, T=25.5, hands=1)
TURN = dict(what="turn", h=0.5, angle=192.0, hands=1)
POINTS = [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.8, 0.0, 0.6)]  # where the field of the current is read, in units of 5 widths
OUT = []


def draw(seed):
    r = np.random.default_rng([880, seed])
    return round(float(r.uniform(0.55, 0.60)), 3), round(float(r.uniform(1.35, 1.5)), 2)


def jobs(seed):
    """group: file: settings"""
    za, R = draw(seed)
    L = dict(LEVELS, za=za, R=R)
    return {
        "O": {"levels_5.json": dict(L, seed=10 * seed), "levels_4.json": dict(L, h=0.4, n=250, seed=10 * seed + 1)},
        "M": {
            "still_4.json": dict(STILL, n=96, w=4.0, spin=[0, 0, 1]),
            "still_6.json": dict(STILL, n=128, w=6.0, spin=[0, 0, 1]),
            "still_tilted.json": dict(STILL, n=96, w=4.0, spin=[3, 0, -4]),
            "turn_4.json": dict(TURN, n=104, B=0.04),
            "turn_2.json": dict(TURN, n=144, B=0.02),
        },
        "J": {"turn_4.json": dict(TURN, n=104, B=0.04), "turn_2.json": dict(TURN, n=144, B=0.02)},
        "K": {
            "alike_levels.json": dict(L, n=96, T=240.0, seed=10 * seed + 2, hands=0),
            "alike_still.json": dict(STILL, n=72, T=40.0, w=4.0, spin=[0, 0, 1], hands=0),
        },
    }


def expected(P):
    """Dirac's equation for this charge at rest, for a wave with the rate and the inertia of the free
    walk on these cells (h = 0: with one speed for light and the wave): kind: levels in order"""
    c = np.sqrt(walk88.inertia(P["h"])) if P["h"] else 1.0
    return {k: [dirac88.level(P["za"] / c, P["R"] / c, *s) for s in v] for k, v in dirac88.STATES.items()}


def expect(seed):
    za, R = draw(seed)
    print("integer %d: the charge at rest has Z alpha = %.3f and the rms radius %.2f hbar/mc" % (seed, za, R))
    for h in (0, 0.5, 0.4):
        e = expected(dict(za=za, R=R, h=h))
        print("  cells of %.1f: " % h + "  ".join(k + " " + " ".join("%.5f" % x for x in v) for k, v in e.items()))


def levels(P):
    b = walk88.Box(P["n"], P["h"], P["hands"])
    b.charge(P["za"], P["R"])
    b.walls(P["wall"], P["rate"])
    psi = b.noise(P["seed"], P["size"], P["longest"])
    c, left = [], []
    for _ in range(int(P["T"] / P["h"] / 2)):
        w, m = b.shells(psi, P["shells"], 1.0)
        c.append(w.ravel())
        left.append(m)
        b.go(psi, 2)
    f, step = walk88.band(np.array(c).T, 2 * P["h"], P["lo"], P["hi"])
    f = np.array([[float("%.4g" % x) for x in (*s.real, *s.imag)] for s in f])
    return dict(wave=f.reshape(3, 2, P["shells"], 2, -1).tolist(), step=step, left=left[:: len(left) // 20])


def still(P):
    b = walk88.Box(P["n"], P["h"], P["hands"])
    psi = b.rest(P["spin"], P["w"])
    N = int(P["T"] / P["h"])
    cur = np.zeros((3, b.n, b.n, b.n), np.float32)
    o = [b.go(psi, 1, cur, read=True).tolist() for _ in range(N)]
    f = b.biot(cur / N, 5 * P["w"] * np.array(POINTS))
    return dict(swept=o, field=f.tolist(), norm=b.spins(psi)[1])


def turn(P):
    """two copies, in the field B and in -B, until each has turned by the angle"""
    s, h, B = walk88.inertia(P["h"]), P["h"], P["B"]
    two = []
    for sign in (1, -1):
        b = walk88.Box(P["n"], h, P["hands"])
        b.field(sign * B)
        two.append((b, b.rest([1, 0, 0], 1 / np.sqrt(B))))
    rec = []
    for _ in range(0, int(np.radians(P["angle"]) / (B * s) / h), 2):
        q = [b.spins(p) for b, p in two]
        c = two[0][0].overlap(two[1][1], two[0][1])[0]
        rec.append([two[0][0].t * h, *q[0][0], q[0][1], *q[1][0], q[1][1], c.real, c.imag])
        for b, p in two:
            b.go(p, 2)
    return dict(rec=rec)


DO = dict(levels=levels, still=still, turn=turn)


def run(seed, folder, groups):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "seed.json"), "w") as f:
        json.dump(dict(seed=seed), f)
    expect(seed)
    for g, files in jobs(seed).items():
        for name, P in files.items():
            path = os.path.join(folder, name)
            if g in groups and not os.path.exists(path):
                print("  %s: %s" % (g, name), flush=True)
                d = dict(DO[P["what"]](P), P=P)
                with open(path + ".part", "w") as f:
                    json.dump(d, f)
                os.replace(path + ".part", path)


def fetch(path, P):
    """the record, or what is wrong with it"""
    try:
        with open(path) as f:
            d = json.load(f)
        if d["P"] != P:
            return None, "not made with the settings of the plan"
        n = int(P["T"] / P["h"]) if "T" in P else 0
        if P["what"] == "levels":
            a = np.array(d["wave"], float)
            f, step = walk88.band(np.zeros((1, n // 2)), 2 * P["h"], P["lo"], P["hi"])
            ok = a.shape == (3, 2, P["shells"], 2, f.shape[1]) and np.isfinite(a).all() and d["step"] == step
            ok = ok and np.isfinite(np.array(d["left"], float)).all() and len(d["left"]) >= 20
        elif P["what"] == "still":
            a, b = np.array(d["swept"], float), np.array(d["field"], float)
            ok = a.shape == (n, 3) and b.shape == (len(POINTS), 3) and np.isfinite(a).all() and np.isfinite(b).all()
            ok = ok and np.isfinite(float(d["norm"]))
        else:
            a = np.array(d["rec"], float)
            steps = len(range(0, int(np.radians(P["angle"]) / (P["B"] * walk88.inertia(P["h"])) / P["h"]), 2))
            ok = a.shape == (steps, 11) and np.isfinite(a).all()
        return (d, "") if ok else (None, "lacks a step or a number")
    except FileNotFoundError:
        return None, "no file"
    except (OSError, KeyError, TypeError, ValueError, IndexError) as e:
        return None, "cannot be read: %r" % e


KINDS = ("S", "P1/2", "P3/2")
LEAST = {"S": 1, "P1/2": 2, "P3/2": 2}  # the first n of each


def line(group, what, ok, note):
    OUT.append(dict(group=group, what=what, value=note, ok=bool(ok)))
    print("  %s  %s: %s" % ("PASS" if ok else "FAIL", what, note))


def near(group, what, x, want, tol):
    line(group, what, np.isfinite(x) and abs(x - want) <= tol, "%.5f (%.5f +- %.5f)" % (x, want, tol))


def stand(d, tops):
    """the lines that stand, for each kind of wave those below its top: [(E, shape in the shells)].
    A shell counts with its distance, so that a line is as large as its share of the wave. Lines that fall
    off within 3000, or have less than 0.04 of the largest, are no lines. Lines of one kind closer than
    0.002 are one: the walk lives on four grids that never meet, and they see the charge at rest a little
    differently. The order of the three steps gives the y axis a place of its own and mixes P1/2 and P3/2
    by some parts in a hundred: a line within 0.0007 of one that is more than four times as large in
    another kind is that one's shadow"""
    P = d["P"]
    far = np.arange(P["shells"]) + 0.5
    w = np.array(d["wave"])
    w = ((w[:, :, :, 0] + 1j * w[:, :, :, 1]) * far[:, None]).reshape(3, 2 * P["shells"], -1)
    out = []
    for k in range(3):
        o = []
        for e, b, g in zip(*walk88.lines(w[k], d["step"], P["lo"], P["hi"], 0.04)):
            s = (abs(b) ** 2).sum()
            if g > 1 / 3000:
                continue
            if o and e - o[-1][0] < 0.002:
                f, n, c = o[-1]
                o[-1] = ((f * n + e * s) / (n + s), n + s, b if s > n else c)
            else:
                o.append((e, s, b))
        out.append(o)
    shadow = lambda k, e, s: any(abs(f - e) < 0.0007 and n > 16 * s for j in range(3) if j != k for f, n, _ in out[j])
    return [[(e, b.reshape(2, -1) / far) for e, s, b in out[k] if e < tops[k] and not shadow(k, e, s)] for k in range(3)]


def nodes(a, far):
    """the shape of a standing wave up to the shell `far`: one phase for all shells. Returns the number
    of changes of sign, and the largest part, over the largest value, that has not this phase"""
    a = a[np.argmax((abs(a) ** 2).sum(1))]  # the spin that is stronger in the start
    a = a * np.exp(-0.5j * np.angle((a * abs(a)).dot(a)))
    x = a.real[:far]
    x = x[abs(x) > 0.02 * abs(x).max()]
    return int((x[1:] * x[:-1] < 0).sum()), abs(a.imag[:far]).max() / abs(a).max()


def smooth(y):
    """mean with a weight that grows from zero and goes back to it: the swing of 2 m drops out"""
    w = np.hanning(len(y) + 2)[1:-1]
    return float((np.asarray(y) * w).sum() / w.sum())


NEAR = {1: 0.004, 2: 0.002, 3: 0.0008}  # a level on cells
LIMIT = {1: 0.002, 2: 0.001, 3: 0.0008}  # a level taken to cells of no size


def read_O(D, seed):
    got = []
    for name in ("levels_5.json", "levels_4.json"):
        d = D[name]
        P = d["P"]
        e, t, c = expected(P), "cells of %.1f: " % P["h"], np.sqrt(walk88.inertia(P["h"]))
        x = {}
        tops = [1 - (1 - e[k][-1]) * (1 + (3 / 4) ** 2) / 2 for k in KINDS]  # half way from n = 3 to n = 4
        for k, top, found in zip(KINDS, tops, stand(d, tops)):
            n = list(range(LEAST[k], 4))
            E = np.array([y for y, _ in found])
            line("O", t + "%s: %d lines below %.4f and no other" % (k, len(n), top), len(E) == len(n), " ".join("%.5f" % y for y in E))
            if len(E) != len(n):
                continue
            x[k] = E
            for m, y, v in zip(n, E, e[k]):
                near("O", t + "%d%s" % (m, k), y, v, NEAR[m])
            if k == "S":
                for m, (y, s) in zip(n, found):
                    near("O", t + "%dS in hydrogen's series 1/n^2: n from the binding" % m, P["za"] / c / np.sqrt(1 / y**2 - 1), m, 0.05)
                    changes, other = nodes(s, min(P["shells"], int(2.2 * m * m * c / P["za"])))
                    line("O", t + "%dS stands: one phase in all shells, %d changes of sign" % (m, m - 1), changes == m - 1 and other < 0.05, "%d, %.3f" % (changes, other))
        got.append((P["h"], x))
    (h, x), (k, y) = got
    e = expected(dict(D["levels_5.json"]["P"], h=0))
    for s in KINDS:
        if s in x and s in y:
            z = y[s] + (y[s] - x[s]) * k * k / (h * h - k * k)
            for i, v in enumerate(z):
                n = LEAST[s] + i
                near("O", "cells of no size, against Dirac's equation: %d%s" % (n, s), v, e[s][i], LIMIT[n])


def read_M(D, seed):
    s = walk88.inertia(0.5)
    g = {}
    for name in ("still_4.json", "still_6.json", "still_tilted.json"):
        d = D[name]
        P = d["P"]
        n = np.array(P["spin"], float) / np.linalg.norm(P["spin"])
        y = 2 * np.array(d["swept"]) @ n / s
        m = len(y) // 2
        g[name] = smooth(y)
        t = "width %.0f%s: " % (P["w"], "" if n[2] > 0 else ", spin tilted")
        near("M", t + "no current at the start", abs(np.array(d["swept"])[0]).max(), 0, 1e-5)
        near("M", t + "the same early and late", smooth(y[:m]) - smooth(y[m:]), 0, 0.02)
        across = 2 * np.array([smooth(q) for q in np.array(d["swept"]).T]) / s
        line("M", t + "along the spin and not across", np.linalg.norm(across - n * (across @ n)) < 0.01, "%.4f along, %.4f across" % (across @ n, np.linalg.norm(across - n * (across @ n))))
        mu = np.array(d["swept"]).mean(0)
        p = 5 * P["w"] * np.array(POINTS)
        r = np.linalg.norm(p, axis=1)[:, None]
        dip = (3 * p * (p @ mu)[:, None] / r**2 - mu) / (4 * np.pi * r**3)
        far = abs(np.array(d["field"]) - dip).max() / abs(dip).max()
        near("M", t + "field of the current at three points %.0f away, against a dipole" % (5 * P["w"]), far, 0, 0.03)
    a, b = 1 / 16, 1 / 36
    near("M", "g/2 from what the paths sweep, for a charge spread over all space", g["still_6.json"] + (g["still_6.json"] - g["still_4.json"]) * b / (a - b), 1, 0.01)
    rate = {}
    for name in ("turn_4.json", "turn_2.json"):
        d = D[name]
        q, B = np.array(d["rec"]), d["P"]["B"]
        k = len(q) // 6
        r = []
        for i, sign in ((1, 1), (5, -1)):
            w = np.unwrap(np.arctan2(q[:, i + 1], q[:, i]))
            r.append(-sign * np.polyfit(q[k:, 0], w[k:], 1)[0] / (B * s))
        rate[name] = np.mean(r)
        near("M", "field %.2f: the two senses of the field turn it alike, backwards" % B, r[0] - r[1], 0, 0.001)
        near("M", "field %.2f: rate of the turn over that of g = 2" % B, rate[name], 1 - 0.78 * B, 0.01)
    near("M", "g/2 from that rate, for a field of no strength", 2 * rate["turn_2.json"] - rate["turn_4.json"], 1, 0.005)


def read_J(D, seed):
    size = {}
    for name in ("turn_4.json", "turn_2.json"):
        d = D[name]
        q, B = np.array(d["rec"]), d["P"]["B"]
        w = [np.unwrap(np.arctan2(q[:, i + 1], q[:, i])) for i in (1, 5)]
        angle = np.degrees(abs(w[0] - w[1]))
        c = q[:, 9] / np.sqrt(q[:, 4] * q[:, 8])
        half = np.cos(np.radians(angle / 2))
        size[name] = a = (c * half).sum() / (half * half).sum()
        t = "field %.2f: " % B
        line("J", t + "the two copies turn past each other by more than 360 degrees", angle[-1] > 360, "%.1f" % angle[-1])
        near("J", t + "their overlap at 360 degrees", np.interp(360, angle, c), -1 + B / 2, B / 2 + 0.003)
        near("J", t + "at 180 degrees", np.interp(180, angle, c), 0, B / 2 + 0.003)
        near("J", t + "the overlap is the cosine of half the angle times", a, 1 - B / 2, 0.005)
        near("J", t + "   and its largest distance from that", abs(c - a * half).max(), 0, B / 2 + 0.003)
        near("J", t + "   and the part of it that is not real", abs(q[:, 10]).max(), 0, 0.001)
    near("J", "for a field of no strength the cosine of half the angle times", 2 * size["turn_2.json"] - size["turn_4.json"], 1, 0.005)


def read_K(D, seed):
    d = D["alike_levels.json"]
    near("K", "what is left beside the charge of the start at the end", d["left"][-1], 0, 0.001)
    y = np.array(D["alike_still.json"]["swept"])[:, 2] * 2 / walk88.inertia(0.5)
    near("K", "what the paths sweep, over that of g = 2", smooth(y), 0, 0.02)
    near("K", "what is left in the box of a charge at rest", D["alike_still.json"]["norm"], 0, 0.05)


READ = dict(O=read_O, M=read_M, J=read_J, K=read_K)
WHAT = dict(O="lines beside a charge at rest", M="moment of a charge at rest", J="a turn by 360 degrees", K="both hands along the spin")


def read(folder, js=None):
    with open(os.path.join(folder, "seed.json")) as f:
        seed = json.load(f)["seed"]
    expect(seed)
    words = {}
    for g, files in jobs(seed).items():
        print("\n%s: %s" % (g, WHAT[g]))
        D, bad = {}, []
        for name, P in files.items():
            D[name], why = fetch(os.path.join(folder, name), P)
            if why:
                bad.append("%s %s" % (name, why))
        if bad:
            words[g] = "NOT RUN"
            print("  " + "; ".join(bad))
        else:
            n = len(OUT)
            try:
                READ[g](D, seed)
            except Exception as e:  # a line that is not found, a rate that is no number
                line(g, "the reader stopped", False, repr(e))
            words[g] = "MET" if all(o["ok"] for o in OUT[n:]) else "NOT MET"
        print("  -> " + words[g])
    if js:
        with open(js, "w") as f:
            json.dump(dict(seed=seed, words=words, lines=OUT), f, indent=1)
    return 0 if all(w == "MET" for w in words.values()) else 1


def main():
    arg = sys.argv[1:]
    js = None
    if "--json" in arg:
        i = arg.index("--json")
        js = arg[i + 1]
        del arg[i : i + 2]
    if len(arg) == 2 and arg[0] == "expect" and arg[1].isdigit():
        return expect(int(arg[1]))
    if len(arg) == 2 and arg[0] == "read":
        return read(arg[1], js)
    groups = arg[3:] or list(READ)
    if len(arg) < 3 or arg[0] != "run" or not arg[1].isdigit() or set(groups) - set(READ):
        sys.exit(__doc__)
    return run(int(arg[1]), arg[2], groups)


if __name__ == "__main__":
    sys.exit(main())
