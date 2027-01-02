#!/usr/bin/env python3
"""mutate88.py programs       spoils one place at a time and asks check88.py for a red line (JOBS=4 for four at a time)
mutate88.py reader OUT        changes and spoils the records in OUT and asks the reader of record88.py to notice

Every line of check88.py and every line of the reader has to turn red at least once."""

import contextlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

FILES = ("walk88.c", "walk88.py", "dirac88.py", "record88.py", "check88.py")
# file, what stands there, what is put in its place, what it does
LIST = [
    ("walk88.c", "const cf s = -I * sin(m * dt);", "const cf s = I * sin(m * dt);", "the clock runs backwards"),
    ("walk88.c", "if (v) light(n3, p, v, h / 6);\n            const int a", "if (v) light(n3, p, v, h / 3);\n            const int a", "light's phase counts one and a half times"),
    ("walk88.c", "const int a = t % 2 ? 2 - j : j;", "const int a = j;", "the order of the axes does not alternate"),
    ("walk88.c", "const cf s = (*up0 - I * *up1) / 2, t = (*dn0 + I * *dn1) / 2;", "const cf s = (*up0 + I * *up1) / 2, t = (*dn0 - I * *dn1) / 2;", "a half turn the wrong way for steps along y"),
    ("walk88.c", "q1[i] = s - t;", "q1[i] = s + t;", "no half turn in steps along x"),
    ("walk88.c", "l0 += Y * c / 2; l1 -= X * c / 2;", "l0 += Y * c / 2; l1 += X * c / 2;", "a wrong sign in the area"),
    ("walk88.c", "const cf g1 = k < n - 1 ? p1[i + d] * conjf(here) : 0;", "const cf g1 = k < n - 1 ? p1[i + d] * here : 0;", "the field's phase has the same sign both ways"),
    ("walk88.c", "const double complex v[3] = {R + L, R - L,", "const double complex v[3] = {R + L, R - 0.5 * L,", "the kinds of waves are mixed"),
    ("walk88.c", "(X + (s ? I : -I) * Y) / r};", "(X + (s ? -I : I) * Y) / r};", "a wave that turns the other way"),
    ("walk88.c", "s0 += 2 * crealf(c); s1 += 2 * cimagf(c); s2 += na - nb; w += na + nb;", "s0 += 2 * crealf(c); s1 += 2 * cimagf(c); s2 += na - nb; w += na;", "half of the norm"),
    ("walk88.py", "erf(np.sqrt(1.5) * b.r / R)", "erf(np.sqrt(2.0) * b.r / R)", "a charge of another size"),
    ("walk88.py", "(-za * erf(", "(-1.1 * za * erf(", "a tenth too much charge"),
    ("walk88.py", "np.exp(1j * b.h * B * a / 2)", "np.exp(1j * b.h * B * a)", "twice the field"),
    ("walk88.py", "return h / np.tan(h)", "return 1 - h * h / 2", "a wrong inertia"),
    ("walk88.py", "mid - np.angle(z) / step", "mid + np.angle(z) / step", "lines mirrored in the band"),
    ("walk88.py", "** 1.5 * 4 * np.pi", "** 1.5 * 2 * np.pi", "twice the magnetic field"),
    ("walk88.py", "return o * b.h / steps if read else None", "return o / steps if read else None", "the area in other units"),
    ("walk88.py", "psi = np.stack([a * g for a in (*u, *u)])", "psi = np.stack([a * g for a in (*u, *(0 * u))])", "a start with a current"),
    ("dirac88.py", "kap = -(l + 1) if j > l else l", "kap = -(l + 1) if j > l else l + 1", "the wrong spin of a level"),
    ("dirac88.py", "x = np.sqrt(1.5) * r / R", "x = np.sqrt(2.5) * r / R", "Dirac's equation with a smaller charge"),
    ("record88.py", "return int((x[1:] * x[:-1] < 0).sum())", "return int((x[1:] * x[:-1] > 0).sum())", "the changes of sign are counted wrongly"),
    ("record88.py", "a = a * np.exp(-0.5j *", "a = a * np.exp(-0.25j *", "a wrong common phase"),
    ("record88.py", "a = a * np.exp(-0.5j * np.angle((a * abs(a)).dot(a)))", "a = abs(a) * (1 + 0j)", "a wave without a phase"),
    ("record88.py", "r = np.random.default_rng([880, seed])", "r = np.random.default_rng(880)", "the integer draws nothing"),
]


def lines(text):
    return [(a, b.strip()) for a, b in re.findall(r"^\s*(PASS|FAIL)  ([^:]+):", text, re.M)]


def programs():
    clean = subprocess.run([sys.executable, os.path.join(HERE, "check88.py")], capture_output=True, text=True)
    want = lines(clean.stdout)
    print("clean: %d lines, %d outside" % (len(want), sum(a == "FAIL" for a, _ in want)), flush=True)
    assert want and clean.returncode == 0, clean.stdout + clean.stderr

    def one(m):
        f, old, new, what = m
        with tempfile.TemporaryDirectory() as d:
            for x in FILES:
                shutil.copy(os.path.join(HERE, x), d)
            t = open(os.path.join(d, f)).read()
            assert t.count(old) == 1, (t.count(old), old)
            open(os.path.join(d, f), "w").write(t.replace(old, new))
            r = subprocess.run([sys.executable, os.path.join(d, "check88.py")], capture_output=True, text=True)
        red = [b for a, b in lines(r.stdout) if a == "FAIL"]
        stopped = r.returncode != 0 and "lines outside" not in r.stdout
        return what, red, stopped

    with ThreadPoolExecutor(int(os.environ.get("JOBS", "1"))) as P:
        res = list(P.map(one, LIST))
    hit, missed = set(), 0
    for what, red, stopped in res:
        missed += not (red or stopped)
        hit.update(red)
        print("%s  %s: %s%s" % ("noticed" if red or stopped else "MISSED ", what, "; ".join(red), " (the program stopped)" if stopped else ""))
    never = [b for _, b in want if b not in hit]
    print("%d of %d places noticed; lines that never turned red: %s" % (len(res) - missed, len(res), never or "none"))
    return missed == 0 and not never


def reader(folder):
    import numpy as np

    import record88 as R

    def ask(d):
        R.OUT.clear()
        t = io.StringIO()
        with contextlib.redirect_stdout(t):
            code = R.read(d)
        return code == 0, [dict(x) for x in R.OUT], t.getvalue()

    ok, base, text = ask(folder)
    print("as made: %d lines, %d outside" % (len(base), sum(not x["ok"] for x in base)), flush=True)
    assert ok, text
    names = {(x["group"], x["what"]) for x in base}
    seed = json.load(open(os.path.join(folder, "seed.json")))["seed"]
    J = R.jobs(seed)
    load = lambda d, n: json.load(open(os.path.join(d, n)))

    def copy(d):
        for f in os.listdir(folder):
            if f.endswith(".json"):
                shutil.copy(os.path.join(folder, f), d)

    def changed(files, change):
        """the lines outside after change(record) of these files"""
        with tempfile.TemporaryDirectory() as d:
            copy(d)
            for n in files:
                q = load(d, n)
                change(q)
                json.dump(q, open(os.path.join(d, n), "w"))
            _, out, _ = ask(d)
        return {(x["group"], x["what"]) for x in out if not x["ok"]}

    def wave(f):
        """f(w, t) changes the complex waves w[kind, spin, shell, time] in place"""

        def c(q):
            a = np.array(q["wave"])
            w = a[:, :, :, 0] + 1j * a[:, :, :, 1]
            f(w, np.arange(w.shape[-1]) * q["step"])
            q["wave"] = np.stack([w.real, w.imag], 3).tolist()

        return c

    def shift(by, kinds=(0, 1, 2)):
        def f(w, t):
            for k in kinds:
                w[k] *= np.exp(-1j * by * t)

        return wave(f)

    def extra(w, t):  # a line more in each kind
        for k in range(3):
            w[k] += 0.3 * abs(w[k]).max() * np.exp(-1j * (0.91 - 0.8) * t)

    def signs(w, t):  # the shells change sign one by one
        w *= (-1.0) ** np.arange(w.shape[2])[None, None, :, None]

    def runs(w, t):  # and here the wave runs outwards
        w *= np.exp(0.5j * np.arange(w.shape[2]))[None, None, :, None]

    def col(name, f):
        def c(q):
            a = np.array(q[name], float)
            f(a)
            q[name] = a.tolist()

        return c

    def turned(by, both=True):
        """the spins turn faster by this factor (of one copy, or of both)"""

        def f(a):
            for i in (1, 5) if both else (1,):
                s, p = np.hypot(a[:, i], a[:, i + 1]), np.unwrap(np.arctan2(a[:, i + 1], a[:, i]))
                a[:, i], a[:, i + 1] = s * np.cos(by * p), s * np.sin(by * p)

        return col("rec", f)

    def put(key, f):
        def c(q):
            q[key] = f(q[key])

        return c

    def add(i, x):
        def f(a):
            a[:, i] += x

        return col("swept", f)

    def scaled(name, i, x):
        def f(a):
            a[..., i] *= x

        return col(name, f)

    O, M, T = list(J["O"]), [n for n in J["M"] if n.startswith("still")], list(J["J"])
    plan = [(O, shift(0.006)), (O, shift(-0.006)), (O[:1], shift(0.002)), (O, shift(-0.02)), (O, wave(extra)), (O, wave(signs)), (O, wave(runs))]
    plan += [(M, add(2, 0.1)), (M, add(0, 0.05)), (M, col("swept", lambda a: a.__imul__(np.linspace(0.8, 1.2, len(a))[:, None]))), (M[:1], scaled("swept", 2, 1.05)), (M, put("field", lambda f: [[1.1 * x for x in y] for y in f]))]
    plan += [(T, turned(1.03)), (T, turned(0.9)), (T, turned(1.05, False)), (T[:1], turned(1.02))]
    plan += [(T, scaled("rec", 9, x)) for x in (-1.0, 0.9)] + [(T[:1], scaled("rec", 9, 0.98)), (T, col("rec", lambda a: a[:, 9:].__iadd__(0.1)))]
    plan += [(["alike_levels.json"], put("left", lambda x: x[:-1] + [0.1])), (["alike_still.json"], add(2, 0.3)), (["alike_still.json"], put("norm", lambda x: 0.3))]
    hit = set()
    for files, c in plan:
        hit |= changed(files, c)
    never = sorted(names - hit)
    print("%d of %d lines turned red; never: %s" % (len(names & hit), len(names), never or "none"), flush=True)

    # records that are not whole
    def refused(groups, spoil):
        with tempfile.TemporaryDirectory() as d:
            copy(d)
            spoil(d)
            ok, _, text = ask(d)
        said = [g for g in J if re.search(r"^%s: .*\n(?:  .*\n)*?  -> NOT RUN" % g, text, re.M)]
        return not ok and set(groups) <= set(said)

    def edit(n, f):
        def s(d):
            q = load(d, n)
            f(q)
            json.dump(q, open(os.path.join(d, n), "w"))

        return s

    nan, got = float("nan"), []
    for n in sorted({n for g in J.values() for n in g}):
        groups = [g for g in J if n in J[g]]
        P = next(J[g][n] for g in groups)
        main_ = {"levels": "wave", "still": "swept", "turn": "rec"}[P["what"]]
        other = next(m for g in J.values() for m, p in g.items() if m != n and p["what"] == P["what"])
        deep = lambda q: q[main_][0][0][0][0] if main_ == "wave" else q[main_][0]
        tests = [lambda d: os.remove(os.path.join(d, n)), lambda d: open(os.path.join(d, n), "r+").truncate(300), lambda d: shutil.copy(os.path.join(d, other), os.path.join(d, n))]
        tests += [edit(n, lambda q: q[main_].pop()), edit(n, lambda q: deep(q).pop()), edit(n, lambda q: deep(q).__setitem__(1, nan)), edit(n, lambda q: deep(q).__setitem__(1, "x"))]
        tests += [edit(n, lambda q: q["P"].__setitem__("h", 0.3)), edit(n, lambda q: q.pop(main_)), edit(n, lambda q: q.pop("P"))]
        if P["what"] == "still":
            tests += [edit(n, lambda q: q.__setitem__("norm", nan)), edit(n, lambda q: q["field"].pop())]
        if P["what"] == "levels":
            tests += [edit(n, lambda q: q["left"].__setitem__(-1, nan)), edit(n, lambda q: q.__setitem__("step", 1.0))]
        for i, t in enumerate(tests):
            got.append(refused(groups, t))
            if not got[-1]:
                print("  not refused: %s, test %d" % (n, i))
    print("%d of %d records that are not whole were refused" % (sum(got), len(got)))
    return not never and all(got)


if __name__ == "__main__":
    if sys.argv[1:] == ["programs"]:
        sys.exit(0 if programs() else 1)
    if len(sys.argv) == 3 and sys.argv[1] == "reader":
        sys.exit(0 if reader(sys.argv[2]) else 1)
    sys.exit(__doc__)
