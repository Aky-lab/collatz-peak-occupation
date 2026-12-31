"""Induced rotation and gap transfer for pairs of close odd paths, using integers."""
from fractions import Fraction
from functools import lru_cache

LEVELS = (1, 2, 4, 8)
TALL, SHORT = 665, 306
A = Fraction(3**665, 1 << 1054)
BINV = Fraction(1 << 485, 3**306)


def reduce_phase(x):
    while x < 1:
        x *= 2
    while x >= 2:
        x /= 2
    return x


def pieces():
    assert 1 < A < BINV < A*BINV < 2
    return ((TALL,Fraction(1),BINV), (SHORT,BINV,A*BINV))


def covering():
    # Nominal phases have to visit [1,A*BINV) within 971 steps.
    cuts = sorted(reduce_phase(Fraction(1,3**j)) for j in range(971))
    assert cuts[0] == 1
    assert all(v <= A*BINV*u for u,v in zip(cuts,cuts[1:]+[2]))
    for n,start,end in pieces():
        x,y = start,end
        for j in range(n):
            assert 1 <= x < y <= 2
            assert j == 0 or x >= A*BINV
            b = 1 if x*3 < 4 else 2
            x,y = x*3/(1<<b), y*3/(1<<b)
        assert 1 <= x < y <= A*BINV
        if n == TALL:
            assert x == A and y == BINV*A
        else:
            assert x == 1 and y == A
