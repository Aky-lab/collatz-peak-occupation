"""Exact checks for docs/cube-carries.md. Python 3.10+ and an optional C compiler."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TABLE = HERE / "cube_carries.txt"
CASES = [(1, 1), (1, 0), (3, 1), (3, 0), (5, 1), (7, 1)]
SCALE = 10**13


def generate():
    with tempfile.TemporaryDirectory(prefix="cube-carries-") as tmp:
        exe = Path(tmp) / ("carry.exe" if os.name == "nt" else "carry")
        cmd = ([os.environ["CC"]] if os.environ.get("CC") else
               ["leanc"] if shutil.which("lake") else ["cc"])
        subprocess.run(cmd + ["-O3", "-o", str(exe), str(HERE / "cube_carries.c")],
                       cwd=ROOT, check=True)

        def run(case):
            return subprocess.check_output([str(exe), *map(str, case)], text=True)

        with ThreadPoolExecutor(max_workers=2) as pool:
            return "".join(pool.map(run, CASES))


def log_series(x):
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    n = 22
    a = sum(2 * t**j / j for j in range(1, 2*n, 2))
    b = 2 * t**(2*n+1) / ((2*n+1) * (1-t*t))
    return a, a+b


LN2 = log_series(Q(2))


def lg(x):
    """Enclose log_2(x) between two rationals."""
    q = Q(x)
    assert q > 0
    k = q.numerator.bit_length() - q.denominator.bit_length()
    if q < Q(2)**k:
        k -= 1
    a, b = log_series(q / Q(2)**k)
    return (k + Q(int(a*SCALE/LN2[1]), SCALE),
            k + Q(int(b*SCALE/LN2[0])+1, SCALE))


def root(x, n):
    """Upper rational nth root of a value between zero and one."""
    assert 0 < x <= 1
    a, b = 0, SCALE
    target = x.numerator * SCALE**n
    while b-a > 1:
        c = (a+b)//2
        if c**n * x.denominator >= target:
            b = c
        else:
            a = c
    assert a**n * x.denominator < target <= b**n * x.denominator
    return Q(b, SCALE)


def table():
    data = TABLE.read_text(encoding="ascii")
    if "--rebuild" in sys.argv:
        assert generate().splitlines() == data.splitlines()
        print("Regenerated all six integer tables and matched every entry.")
    rows = iter(data.splitlines())
    entries = {}
    shifts = {}
    for kind, cyclic in CASES:
        head = next(rows).split()
        assert (int(head[1]), int(head[3])) == (kind, cyclic)
        cube = list(map(int, next(rows).split()[1:]))
        assert cube[0] == int(head[5]) and cube[1] == cube[0]**2 and len(cube) == 10
        triple = int(next(rows).split()[1])
        entries[kind, cyclic] = [cube[0], triple] + cube[3:]
        if kind == 1:
            v = [0]
            for k in [1, *range(3, 10)]:
                label, j, h, where = next(rows).split()
                assert label == "shift" and int(j) == k and 1 <= int(where) <= 80
                denom = triple if k == 1 else 2**16 * cube[k]
                v.append(root(Q(int(h), denom), 1 if k == 1 else 2**(k-2)))
            shifts[cyclic] = v
    assert not list(rows)
    return entries, shifts


def alphabet(code):
    """Direct height enumeration, with the unscaled offset and final height."""
    a = [1 if c == "A" else 2 for c in code]
    caps = [1 if c in "1B" else 2 for c in code]
    states = {(0, caps[0], 0)}
    for q, cap in zip(a, caps):
        states = {(3*z + (1 << (i+2-h)), h+q-1, i+q)
                  for z, top, i in states for h in range(min(top, cap)+1)}
    return [(z, h-a[-1]+1) for z, h, _ in states]


def check_alphabets(entries):
    lows = alphabet("1ABAB")
    low = {z//2: h for z, h in lows}
    assert len(low) == 30 and sum(low.values()) == 11 and max(low)-min(low) == 523
    lead = [(x+128*c, c) for x, h in low.items() for c in range(h+1)]
    assert len({x % 256 for x, _ in lead}) == len(lead) == 41
    raw = alphabet("2ABAB2ABABAB")
    assert len(raw) == 6766
    high = []
    for c in (0, 1):
        actual = [(z, h) for z, h in raw if z % 2 == c]
        v = [((z-3**12*c)//2, h) for z, h in actual]
        high.append(v)
        ext = [x + 2**18*d for x, h in v for d in range(h+1)]
        assert len({x % 2**19 for x in ext}) == len(ext)
        kind = 1+2*c
        assert entries[kind, 1][0] == len(v) == entries[kind, 0][0]
        assert entries[kind+4, 1][0] == len(ext)
        if c == 0:
            assert max(v)[0]-min(v)[0] == 2868089
    # Carry range bound on any prefix before another ordinary twelve-step block.
    assert max(raw)[0]-min(raw)[0] == 5913325
    b = Q(2*(523*3**12 + 128*5913325), 2**27)
    assert b < 16
    for _ in range(3):
        b = b * Q(3**12, 2**19) + Q(2*5913325, 2**20)
        assert b < 80
    return dict((x % 256, t) for x, t in lead)


def histograms(lead):
    """Expand only the 41-element alphabet. One label per vertex."""
    counts = [Counter() for _ in range(9)]
    counts[0].update(lead.values())
    pairs = defaultdict(Counter)
    for (x, u), (y, v) in product(lead.items(), repeat=2):
        pairs[(x-y) % 256][u+v] += 1
    for p in pairs.values():
        for (u, a), (v, b), (w, c) in product(p.items(), repeat=3):
            counts[1][u+v+w] += a*b*c

    def go(points, axes, mult):
        if axes >= 3:
            for v in points.values():
                counts[axes-1][v] += mult
        if axes == 9:
            return
        if len(points) == 1:
            u = next(iter(points.values()))
            for j in range(max(axes+1, 3), 10):
                counts[j-1][u << (j-axes)] += mult
            return
        subs = defaultdict(dict)
        for (x, u), (y, v) in product(points.items(), repeat=2):
            d = (x-y) % 256
            if d <= 128:
                subs[d][x] = u+v
        for d, group in subs.items():
            go(group, axes+1, mult if d in (0, 128) else 2*mult)

    go(lead, 0, 1)
    assert counts[2][0] == 18288
    assert sum(counts[2].values()) == 59013
    return counts


def coefficients():
    c = [Q(1)]
    for s in [2]*7 + [3]:
        tau = c[0]/s + sum(c[1:])
        c = [(1-tau)/2, c[0]/(2*s)] + [x/2 for x in c[1:]]
    return c


def charges(hist, entries, shifts):
    lengths = [1, 6] + [2**k for k in range(3, 10)]
    c = coefficients()
    assert sum(a*n for a, n in zip(c, lengths)) == Q(43, 12)
    mod, full = entries[1, 1], entries[1, 0]
    odd, odd_full = entries[3, 1], entries[3, 0]
    wide0, wide1 = entries[5, 1], entries[7, 1]
    units = [Q(0)]*3
    for i, size in enumerate(lengths):
        def mix(a, b):
            f = Q(b, a) if size == 1 else root(Q(b, a), size)
            return a * sum(m * f**j for j, m in hist[i].items())
        initial = mix(mod[i], odd[i])
        wide = mix(wide0[i], wide1[i])
        if i == 0:
            # At size one the marker of the second raised start is known exactly.
            assert initial == 153105 and wide == 209156
            wide = initial + (wide-initial)*Q(odd[i], mod[i])
            cost = [initial * mod[i]**2, initial * mod[i]**3, wide * mod[i]**3]
        else:
            z = Q(full[i], mod[i])
            w = max(z, Q(odd_full[i], odd[i]))
            rm, rz = shifts[1][i], shifts[0][i]
            assert 0 < rz <= rm < 1 and 0 < z <= w < 1
            X, Y, save = Q(1), Q(1), [Q(1)]
            for _ in range(3):
                X, Y = Y + z*(X-Y), rm*Y + z*rz*(X-Y)
                assert 0 < Y <= X <= 1
                save.append(Y + w*(X-Y))
            cost = [initial * mod[i]**2 * save[2],
                    initial * mod[i]**3 * save[3],
                    wide * mod[i]**3 * save[2]]
            print("row", i, "shift factors below", ceiling(rm), ceiling(rz),
                  "charges after 2 and 3 blocks below", ceiling(save[2]), ceiling(save[3]))
        for j, price in enumerate(cost):
            units[j] += c[i]*lg(Q(int(price*SCALE)+1, SCALE))[1]
    return units


def ceiling(x):
    y = int(x * 10**10)+1
    assert Q(y, 10**10) > x > 0
    return f"{y//10**10}.{y%10**10:010d}"
