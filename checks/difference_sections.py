"""Integer sections for docs/locked-differences.md. Python 3.10+ standard library."""
from __future__ import annotations

import math
import sys
from collections import Counter
from decimal import Decimal, Inexact, Rounded, localcontext
from pathlib import Path

import cube_carries as base

T, N = 3**12, 2**19
TABLE = Path(__file__).with_suffix(".txt")


def corr(a, b=None):
    """Circular cross-correlation, using carry-free decimal convolution."""
    if b is None:
        b = a
    n = len(a)
    assert len(b) == n and min(a) >= 0 and min(b) >= 0
    # Cauchy bounds even the sum of the two pieces after wraparound.
    bound = max(sum(v*v for v in x) for x in (a, b))
    size = len(str(bound))
    enc = "".join(str(v).zfill(size) for v in a)
    rev = "".join(str(v).zfill(size) for v in reversed(b))
    with localcontext() as ctx:
        ctx.Emax = 2*len(enc)+2
        ctx.prec = ctx.Emax
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        prod = format(Decimal(enc)*Decimal(rev), "f").zfill(2*len(enc))
    assert len(prod) == 2*len(enc)
    c = [int(prod[i:i+size]) for i in range(0,len(prod),size)]
    result = [u+v for u,v in zip(c,c[n:])]
    assert sum(result) == sum(a)*sum(b)
    assert result[0] == sum(x*y for x,y in zip(a,b))
    assert max(result) <= bound
    if a is b:
        assert result[1:] == result[:0:-1] and result[0] == max(result)
    return result


def canon(cnt):
    """Dropping a translation, reflection or common multiplier is exact."""
    if not cnt:
        return (), 0
    g = math.gcd(*cnt.values())
    shapes = []
    for sign in (-1, 1):
        m = min(sign*k for i,j,k in cnt)
        shapes.append(tuple(sorted(
            (i if sign > 0 else j, j if sign > 0 else i, sign*k-m, mult//g)
            for (i,j,k), mult in cnt.items())))
    return min(shapes), g


def shapes():
    lead = [(z//2+128*c,c) for z,h in base.alphabet("1ABAB") for c in range(h+1)]
    by_residue = [Counter() for _ in range(256)]
    for x,i in lead:
        for y,j in lead:
            k,d = divmod(x-y,256)
            by_residue[d][i,j,k] += 1
    return [canon(cnt) for cnt in by_residue]


def letters(ext):
    raw = base.alphabet("2ABAB2ABABAB")
    return [[(z-T*c)//2+N//2*s for z,h in raw if z%2 == c
             for s in range(h+1 if ext else 1)] for c in (0,1)]


def indicator(values):
    a = [0]*N
    for v in values:
        a[v%N] += 1
    assert max(a) == 1
    return a


def moments(r):
    return sum(v**3 for v in r), sum(v**3 for v in corr([v*v for v in r]))


def generate():
    data = []
    forms = sorted({f for f,g in shapes() if g})
    assert len(forms) == 77
    for ext in (0,1):
        a,b = map(indicator, letters(ext))
        xy = corr(a,b)
        assert xy[1] == sum(a[i]*b[i-1] for i in range(N))
        r = {(0,0): corr(a), (0,1): xy, (1,0): xy[:1]+xy[:0:-1], (1,1): corr(b)}
        for j in (0,1):
            data.append((ext,-1-j,*moments(r[j,j])))
        for idx,f in enumerate(forms):
            if idx % 10 == 0:
                print(f"Extended {ext}, section {idx+1} of {len(forms)}", flush=True)
            tot = [0]*N
            for i,j,k,mult in f:
                shift = -T*k % N
                z = r[i,j]
                tot = [u+mult*v for u,v in zip(tot,z[shift:]+z[:shift])]
            data.append((ext,idx,*moments(tot)))
    return "\n".join(" ".join(map(str,row)) for row in data)+"\n"


def read():
    data = TABLE.read_text(encoding="ascii")
    if "--sections" in sys.argv:
        assert generate().splitlines() == data.splitlines()
        print("Regenerated all high alphabets and 154 sections.")
    rows = [tuple(map(int,s.split())) for s in data.splitlines()]
    result = {(ext,k):(b,w) for ext,k,b,w in rows}
    assert len(result) == len(rows) == 158
    assert all(0 < w <= b**4 for b,w in result.values())
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    print(generate(),end="")

