"""Directional cube prices, exact upper roundings. Python 3.10+ and a C compiler."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from math import isqrt
from pathlib import Path

import cube_carries as base
from difference_sections import N, T, corr

TABLE = Path(__file__).with_suffix(".txt")
DEN = 256
# Numerators with denominator 16, indexed by cube dimension.
POWER = {3:13,4:12,5:11,6:10,7:10,8:10,9:9}


def alphabets():
    low = base.alphabet("1ABAB")
    lead = [3*(z//2)-128*c for z,h in low for c in range(h+1)]
    raw = base.alphabet("2ABAB2ABABAB")
    high = {(z//2,h) for z,h in raw if z%2 == 0}
    assert all(((z-T)//2+2*T//3,h) in high for z,h in raw if z%2)
    regular = [v for v,h in high]
    extend = [3*v-N//2*s for v,h in high for s in range(h+1)]
    for m,x,n in ((256,lead,41),(N,regular,4141),(N,extend,5657)):
        assert len({v%m for v in x}) == n == len(x)
        assert max(x)-min(x) < 32*m
        minimum = min(x)
        yield m,sorted(v-minimum for v in x)


def calculate(output,m):
    def extend(x):
        assert len(x) == m//2+1
        return x+x[-2:0:-1]
    row = iter(output.splitlines())
    lifts = extend(list(map(int,next(row).split()[1:])))
    counts = list(map(int,next(row).split()[1:]))
    assert len(counts) == 10 and lifts[0] == 1
    assert next(row).startswith("triples ")
    for k in range(3,10):
        tag,i,*rest = next(row).split()
        assert tag == "direction" and int(i) == k
        f = extend(list(map(int,rest)))
        assert f[0] == counts[k-1] and sum(f) == counts[k]
        assert all((u == 0) == (v == 0) for u,v in zip(f,lifts))
        g = []
        for u,v in zip(f,lifts):
            p = POWER[k]
            x = DEN**16*u**p*v**(16-p)
            y = isqrt(isqrt(isqrt(isqrt(x))))
            if y**16 != x:
                y += 1
            assert y**16 >= x and (y == 0 or (y-1)**16 < x)
            g.append(y)
        a = corr(g)
        moment = sum(t*t for t in a)
        yield counts[k],moment
    assert not list(row)


def generate():
    with tempfile.TemporaryDirectory(prefix="cube-directions-") as tmp:
        exe = Path(tmp)/("sections.exe" if os.name == "nt" else "sections")
        cmd = ([os.environ["CC"]] if os.environ.get("CC") else
               ["leanc"] if shutil.which("lake") else ["cc"])
        subprocess.run(cmd+["-O3","-o",str(exe),str(base.HERE/"fractional_sections.c")],
                       cwd=base.ROOT,check=True)
        for group,(m,x) in enumerate(alphabets()):
            input_data = " ".join(map(str,[m,len(x),*x]))+"\n"
            output = subprocess.check_output([str(exe)],input=input_data,text=True)
            for k,(b,w) in enumerate(calculate(output,m),3):
                yield group,k,b,w


def read(entries,hist):
    rows = [tuple(map(int,s.split())) for s in TABLE.read_text(encoding="ascii").splitlines()]
    if "--directions" in sys.argv:
        assert list(generate()) == rows
        print("Regenerated all 21 directional cube tables with their lifts.")
    data = {}
    assert len(rows) == 21
    for g,k,b,w in rows:
        expect = sum(hist[k-1].values()) if g == 0 else entries[4*g-3,1][k-1]
        assert b == expect and w > 0
        data[g,k-1] = base.Q(w,DEN**4)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    for row in generate():
        print(*row,flush=True)

