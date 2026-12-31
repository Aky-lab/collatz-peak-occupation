"""Bounds for the six shifted correlations of a difference array."""
import math
from pathlib import Path
import sys

from difference_sections import N, T, corr, letters

SHIFTS = Path(__file__).with_name("difference_shifts.txt")
DEN = 256


def table():
    for m,c in ((N,0), (2*N,0), (2*N,1)):
        a = [0]*m
        for x in letters(0)[c]:
            a[x % m] += 1
        assert max(a) == 1
        r = corr(a)
        u = corr([v*v for v in r])
        w = sum(v**3 for v in u)
        if c:
            yield m,c,w,0,0
            continue
        del a,r
        f = [math.isqrt(x*DEN**2)+1 if x else 0 for x in u]
        assert all((v-1)**2 < x*DEN**2 <= v*v if v else x == 0 for x,v in zip(u,f))
        assert f[1:] == f[:0:-1]
        del u
        # The fifth power is computed once per entry for all 160 shifts.
        p = [x**5 for x in f]
        def shifted(h):
            s = (T*h) % m
            return sum(x*y for x,y in zip(p,f[s:]+f[:s]))
        best,where = max((shifted(h),h) for h in range(1,161))
        assert best < w*DEN**6
        yield m,c,w,best,where
        del f,p


def read():
    rows = [tuple(map(int,s.split())) for s in SHIFTS.read_text(encoding="ascii").splitlines()]
    if "--shifts" in sys.argv:
        assert rows == list(table())
        print("Regenerated all 320 shifted tests and both doubled moduli.")
    assert [(m,c) for m,c,*_ in rows] == [(N,0),(2*N,0),(2*N,1)]
    assert all(1 <= row[-1] <= 160 for row in rows[:2])
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    for row in table():
        print(*row,flush=True)

