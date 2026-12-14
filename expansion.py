"""Independent direct expansion of the paired-wedge construction."""
from collections import Counter
from itertools import product


def audit(d):
    B = 4*d
    r, c, delta = [], [], []
    for s in range(1, d+1):
        i = 4*(s-1)
        shift = (d+s)*B
        delta.append(shift)
        r.extend([i, i+1, i+shift+(s+1)%2, i+shift+s%2])
        c.extend([i, i+1, i+shift, i+3])
    offsets = [v+sum((1 << (j-1-h))*delta[h] for h in range(j))
               for j,v in enumerate(delta)]
    terms = Counter()
    for bits in product([0,1],repeat=d):
        t = sum(x*y for x,y in zip(bits,offsets))
        sign = (-1)**sum(bits)
        for j,y in enumerate(c):
            terms[r[j]+t,y+t] += sign
            terms[r[(j+1)%B]+t,y+t] -= sign
    m = (B-2)*2**d + 2
    assert set(terms.values()) == {-1,0,1}
    assert sum(map(abs,terms.values())) == 2*m
    byrow = {x:y for (x,y),v in terms.items() if v == 1}
    bycol = {y:x for (x,y),v in terms.items() if v == -1}
    assert len(byrow) == len(bycol) == m
    assert set(byrow.values()) == set(bycol)
    assert set(bycol.values()) == set(byrow)
    start = x = min(byrow)
    seen = set()
    while x not in seen:
        seen.add(x)
        x = bycol[byrow[x]]
    assert x == start and len(seen) == m and m%2 == 0
    for a in range(d+2):
        for b in range(d+2-a):
            assert sum(v*x**a*y**b for (x,y),v in terms.items()) == 0
    print(d,m,max(max(e) for e in terms), "OK")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for d in range(1,7):
        audit(d)
