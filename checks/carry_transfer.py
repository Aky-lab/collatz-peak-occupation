"""Integer ceiling for two carry counts. Run with --rebuild to regenerate.

Only the long replay needs a C compiler and several minutes. --controls
runs the independent direct comparisons without rebuilding the long rows.
"""

from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

import close_pairs as cp
import cube_carries as cc
import fractional_sections as fs
import gap_sections as gs
import locked_differences as old


TABLE = Path(__file__).with_suffix(".txt")
RATIOS = [(Q(x),Q(y)) for x,y in [
    ("5.787","41"),("5.8","24"),("5.81","11"),("5.815","5"),("5.82","0.4")]]
SCALE = 1 << 25


def build(tmp,v,plain=False):
    extension = ".exe" if os.name == "nt" else ""
    exe = Path(tmp)/("carry"+str(v)+("plain" if plain else "")+extension)
    cmd = ([os.environ["CC"]] if os.environ.get("CC") else
           ["leanc"] if shutil.which("lake") else ["cc"])
    flags = ["-DPLAIN"] if plain else []
    subprocess.run(cmd+["-O3","-DV="+str(v),*flags,"-o",str(exe),
                        str(TABLE.with_suffix(".c"))],cwd=cc.ROOT,check=True)
    return exe


def factors(exe,v,word,radius):
    output = subprocess.check_output([str(exe),word,str(radius)],text=True).splitlines()
    verts,r,size,n,s = map(int,output[0].split())
    assert (verts,r,n,s) == (v,radius,len(word),SCALE) and size > 0
    values = list(map(int,output[1:]))
    assert len(values)==n and all(0<a<=729*SCALE for a in values)
    return values


def direct(word):
    # Keep the actual incoming divisor inequality. Do not use any mask rule.
    m = 1
    items = [(0,1)]
    for ch in word:
        k = 2 if ch=="A" else 4
        letters = (2,4) if ch=="B" else (1,2,4)
        items = [(3*z+m*c,max(1,2*c//k))
                 for z,lo in items for c in letters if c>=lo]
        m *= k
    counts = Counter(z % m for z,_ in items)

    def sub(v):
        d = {}
        for x,a in v.items():
            for y,b in v.items():
                d.setdefault((x-y)%m,Counter())[x] += a*b
        return d.values()

    six,eight = 0,0
    for q in sub(counts):
        six += sum(q.values())**3
        eight += sum(sum(t.values())**2 for t in sub(q))
    return {6:six,8:eight}


def controls(programs,plain):
    # Include B after both kinds of divisor. The prefixes are independent
    # computations because an initial rule may depend on the preceding date.
    words = sorted({w[:j] for w in ("ABABABD","BBABDAB","DABBDAB",
                                     "BABABBD","DABABAB","ABBABDA")
                    for j in range(1,len(w)+1)})
    near = 0
    for w in words:
        d = direct(w)
        for v in (6,8):
            lifts = factors(programs[v],v,w,4)
            assert prod(lifts) >= d[v]*SCALE**len(w)
            near += int(100*prod(lifts) < 101*d[v]*SCALE**len(w))
    assert near > len(words)
    assert direct("BB")[6]>0
    print(2*len(words),"direct modular comparisons,",near,"within one percent")
    tested = 0
    for w in ("DABBDAB", "BBABABD","ABBABDA",next(gs.patterns(Q("5.82")))[:51]):
        for r in (1,2,3):
            assert factors(programs[8],8,w,r)==factors(plain,8,w,r)
            tested += len(w)
    print(tested,"normalizing factors identical with symmetry disabled")


def upper(values):
    top = prod(values)
    n = len(values)
    power = top.bit_length()-1
    assert power >= 80 and SCALE==1<<25
    frac = Q((top>>(power-80))+1,1<<80)
    assert 1<=frac<=2 and frac*2**power>top
    value = (cc.lg(frac)[1]+power-25*n)/(n*cc.lg(3)[0])
    return int(value*10**10)+1


def generate(programs):
    # The largest F gives supersets of both alphabets at all five ratios.
    long,short = (word[:-1] for word in gs.patterns(Q("5.82")))
    assert (len(long),len(short))==(665,306) and long[0]=="A"
    for v,r in ((6,24),(8,16)):
        a = factors(programs[v],v,long*8,r)
        b = factors(programs[v],v,short,r)
        for count in (7,8):
            # C reads from the end. Prefixes of its output price suffixes.
            yield v,r,665*count,upper(a[:665*count])
        yield v,r,306,upper(b)


def read():
    cp.covering()
    assert cp.A**23<cp.BINV<cp.A**24
    rows = [tuple(map(int,line.split()))
            for line in TABLE.read_text(encoding="ascii").splitlines()]
    if "--controls" in sys.argv or "--rebuild" in sys.argv:
        with tempfile.TemporaryDirectory(prefix="carry-transfer-") as tmp:
            programs = {v:build(tmp,v) for v in (6,8)}
            controls(programs,build(tmp,8,True))
            if "--rebuild" in sys.argv:
                assert list(generate(programs)) == rows
                print("Rebuilt all",len(rows),"upper bounds from the digit rules")
    prices = {}
    seen = set()
    for v,r,n,p in rows:
        key = v,665 if n!=306 else 306
        assert (v,r,n) not in seen and p>0
        seen.add((v,r,n))
        prices[key] = max(prices.get(key,0),Q(p,10**10))
    assert seen=={(v,r,n) for v,r in ((6,24),(8,16)) for n in (665*7,665*8,306)}
    return prices


def pricing():
    entries,shifts = cc.table()
    hist = cc.histograms(cc.check_alphabets(entries))
    sec = fs.read(entries,hist)
    total = [Q(0)]*5
    mass = cc.coefficients()
    cols = range(3,9)
    alpha = {i: Q(fs.POWER[i+1],16) for i in cols}
    ratio = {i: 1/(Q(1,4)+a) for i,a in alpha.items()}
    head = mass[0] + sum(mass[i]*(1-ratio[i]) for i in cols)
    omega = Q(43,12)
    assert 0 < head < Q(1,2)
    for i,c,boxes in old.packet_rows(hist,entries,shifts,True):
        if i in (1,2):
            assert c == (mass[1]/3 if i==1 else mass[2])
            continue
        if i == 0:
            c = head
        if i in cols:
            z = ratio[i]
            omega += c*(1-z+2*z*(1-alpha[i]))
            A,B,E = (sec[g,i] for g in range(3))
            weights = [A*B**3, A*B**4, A*E*B**3, A*E*B**2, A*E**2*B**2]
        for j,box in enumerate(boxes):
            x = cc.lg(old.rounded_up(box))[1]
            if i in cols:
                y = cc.lg(weights[j])[1]
                x = z*(x+y)/4
            total[j] += c*x
    print("Alphabet coefficient",head,"translation cost",omega)
    print("Other costs",*(cc.ceiling(x) for x in total))
    return total,omega,mass[1]/3,mass[2]


def rate(unit,F,prices,ppm):
    total,omega,c6,c8 = unit
    lg = cc.lg
    l,h = lg(3)
    al,ah,dl,dh = 8-5*h,8-5*l,12*l-19,12*h-19
    el,eh = lg(F*Q(128,729))
    assert dl < el <= eh < al-2*dh
    assert lg(F/4)[0] > 2-l and lg(F/4)[1] < l-1
    freq = [0,0,ah-2*dl-el,4*dh-al,eh-dl]
    assert min(freq) >= 0
    base = sum(x*y for x,y in zip(total,freq))/l
    # Length frequencies of the two induced pieces, not fractions of words.
    a,b = 485-306*l,665*h-1054
    assert a>0 and b>0
    for v,c in ((6,c6),(8,c8)):
        base += c*(665*a*prices[v,665]+306*b*prices[v,306])
    high = (ppm + Q(1,1000))/10**6
    t = high/(Q(585,1000)+high)
    assert 1 + omega*lg(t)[1]/h < 0
    penalty = omega*((h-1)*lg(1/(1-t))[1]+high*lg(1/t)[1])/l
    bound = base+penalty+Q(1,10**7)/l
    print(f"F={F} above {ppm} ppm, base < {cc.ceiling(base)}, "
          f"including excursions and tolerance < {cc.ceiling(bound)}")
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    assert tuple(gs.patterns(Q("5.8207")))==tuple(gs.patterns(Q("5.82")))
    data = read()
    unit = pricing()
    for f,ppm in RATIOS:
        assert rate(unit,f,data,ppm)<Q(49999,100000)

    for f,ppm in [("5.82","0.65"),("5.8205","0.2"),("5.8207","0.05")]:
        assert rate(unit,Q(f),data,Q(ppm)) < Q("0.4999995")
