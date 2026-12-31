"""Exact scalar replay for docs/locked-differences.md. Python 3.10+."""
from __future__ import annotations

from fractions import Fraction as Q

import cube_carries as base
import difference_sections as sec
import difference_shifts as carry


def rounded_up(x):
    return Q(int(x*base.SCALE)+1, base.SCALE)


def sixth(x):
    """Integer upper bound for a sixth root times SCALE."""
    a,b = 0,1
    t = x*base.SCALE**6
    while b**6 < t:
        b *= 2
    while b-a > 1:
        k = (a+b)//2
        if k**6 < t:
            a = k
        else:
            b = k
    assert a**6 < t <= b**6
    return b


def prefixes(table):
    sh = sec.shapes()
    forms = sorted({f for f,g in sh if g})
    assert len(forms) == 77 and len(sh) == 256
    result = []
    for ext in (0,1):
        lookup = {f:table[ext,i] for i,f in enumerate(forms)}
        total = sum(g**3*lookup[f][0] for f,g in sh if g)
        weights = [g*g*sixth(lookup[f][1]) if g else 0 for f,g in sh]
        price = Q(sum(v**3 for v in sec.corr(weights)),base.SCALE**6)
        assert price < total**4
        print("Extended" if ext else "Ordinary","prefix triple",total,
              "and W bounded by",int(price)+1)
        result.append((total,price))
    return list(zip(*result))


def transfer(rm,rz,z):
    """Total continuation price and its values at two incoming conditions."""
    assert 0 < rz <= rm < 1 and 0 < z < 1
    X,Y = Q(1),Q(1)
    pairs = [(X,Y)]
    for _ in range(3):
        X,Y = Y+z*(X-Y),rm*Y+z*rz*(X-Y)
        assert 0 < Y <= X <= 1
        pairs.append((X,Y))

    def cost(j,w):
        X,Y = pairs[j]
        assert 0 < w <= 1
        return Y+w*(X-Y)
    return cost


def second_marker(regular,extended,D,O,size):
    """Mixed inequality with marker of the second raised start."""
    assert 0 < regular <= extended and 0 < O <= D
    if size == 1:
        return regular+(extended-regular)*Q(O,D)
    t = base.root(Q(O,D),size)
    r = base.root(Q(regular,extended),size)
    return extended*(t+(1-t)*r)**size


def packet_rows(hist,entries,shifts,extended=False):
    table = sec.read()
    rows = carry.read()
    for ext in (0,1):
        for j in (0,1):
            assert table[ext,-1-j][0] == entries[1+2*j+4*ext,1][1]
    triple,weighted = prefixes(table)
    v = [1,6] + [1 << i for i in range(3,10)] + [24]
    c = base.coefficients()
    c.append(c[1]/6)
    c[1] /= 3
    assert sum(a*n for a,n in zip(c,v)) == Q(43,12)
    for i,size in enumerate(v):
        if i == 9:
            D,O = [table[0,-1-j][1] for j in (0,1)]
            assert rows[0][2] == D
            z,w = Q(rows[1][2],D),Q(rows[2][2],O)
            w = max(z,w)
            rm,rz = [Q(row[3],carry.DEN**6*row[2]) for row in rows[:2]]
            init,wide = weighted
            print("W shift factors below",base.ceiling(rm),base.ceiling(rz),
                  "doubled ratios at most",base.ceiling(z),base.ceiling(w))
        else:
            D,O = entries[1,1][i],entries[3,1][i]
            if i == 1:
                init,wide = triple
            else:
                def mix(A,B):
                    t = Q(B,A) if i == 0 else base.root(Q(B,A),size)
                    return A*sum(n*t**k for k,n in hist[i].items())
                init = mix(D,O)
                wide = mix(entries[5,1][i],entries[7,1][i])
            if i > 0:
                z = Q(entries[1,0][i],D)
                w = max(z,Q(entries[3,0][i],O))
                rm,rz = shifts[1][i],shifts[0][i]

        tagged = second_marker(init,wide,D,O,size)
        assert tagged <= wide
        if i == 0:
            assert init == 153105 and wide == 209156
            L2 = L3 = Lplus = Q(1)
        else:
            L = transfer(rm,rz,z)
            # Exact prefix counts improve the total, but do not by
            # themselves give an improved fraction with all carries zero.
            first = Q(1) if i in (1,9) else w
            L2,L3,Lplus = L(2,first),L(3,first),L(2,w)
        cost = [init*D**2*L2, init*D**3*L3, tagged*D**3*Lplus]
        if extended:
            # At the next calendar cut there are LEED and LEEED as well.
            single = Q(1) if i == 0 else L(1,w)
            a,b = [(entries[g,1][i] if i != 9 else table[1,-1-j][1])
                   for j,g in enumerate((5,7))]
            r0 = second_marker(D,a,D,O,size)
            r1 = second_marker(O,b,D,O,size)
            assert 0 < r1 <= r0
            twice = second_marker(init,wide,r0,r1,size)
            cost += [tagged*D**2*single, twice*r0*D**2*single]
        yield i,c[i],cost
