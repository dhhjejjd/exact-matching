"""Carry tests on exact integers. Run beside rolle.py and signhit.py."""
from itertools import product
from random import Random
from rolle import probe,recover


def multiply(p,d,w):
    out = p+[0]*d
    for i,x in enumerate(p):
        out[i+d] += w*x
    return out


def carry(levels,k):
    p,d = [1],1
    for gain,values in levels:
        assert gain%d==0
        q = gain//d
        p = p[k%q::q]
        if not p:
            return []
        k //= q
        d = gain
        for w in values:
            p = multiply(p,1,w)
    return p


def layers():
    rng = Random(99)
    total = 0
    for _ in range(300):
        levels = []
        d = 1
        for _ in range(rng.randrange(1,5)):
            levels.append((d,[rng.randint(1,6) for _ in range(rng.randint(1,7))]))
            d *= rng.randrange(2,5)
        levels.append((d,[rng.choice([-3,-2,-1,1,2,3]) for _ in range(rng.randrange(7))]))
        raw = [1]
        for g,V in levels:
            for v in V:
                raw = multiply(raw,g,v)
        for r in range(d):
            p = carry(levels,r)
            direct = raw[r::d]
            if not p:
                assert not any(direct)
            else:
                assert p==direct and p[0] and p[-1]
                assert all(a or b for a,b in zip(p,p[1:]))
            total += 1
    print(total,"residue sections checked")


def coprime():
    from math import prod
    for moduli in ((2,3),(2,3,5),(3,5,7)):
        L = prod(moduli)
        raw = [1]
        factors = []
        for j,q in enumerate(moduli):
            p = [1]
            for i in range(2*q+1):
                w = (-1)**j*(i+1)
                raw = multiply(raw,L//q,w)
                p = multiply(p,1,w)
            factors.append(p)
        for r in product(*(range(q) for q in moduli)):
            start = sum(a*(L//q) for a,q in zip(r,moduli))
            p = [1]
            for a,q,f in zip(r,moduli,factors):
                g = f[a::q]
                out = [0]*(len(p)+len(g)-1)
                for i,x in enumerate(p):
                    for j,y in enumerate(g):
                        out[i+j] += x*y
                p = out
            direct = raw[start::L]
            assert p==direct[:len(p)] and not any(direct[len(p):])
            assert not any(raw[start%L:start:L])
            assert all(a or b for a,b in zip(p,p[1:]))
    print("coprime sections passed")


def graph(gains,ratios):
    # Realize the requested ratios at the two pivot labels 0,1.
    E,C = [],[]
    n = 0
    for g,w in zip(gains,ratios):
        h = max(g,2)
        for j in range(2*h):
            i = len(E)
            E.append((n+j,n+(j+1)%(2*h),int(j%2 and j<2*g)))
            C.append(1 if i<2 else i*(i-1)*(w if j==1 else 1))
        n += 2*h
    return n,E,C


def check():
    for gains,ratios in [([4,1,1,1,1,2,2,4],[1,1,1,1,1,2,2,-1]),
                         ([6,1,1,2,2,6],[1,-1,-2,1,4,-2]),
                         ([6,2,2,6],[1,1,1,-3])]:
        n,E,C = graph(gains,ratios)
        labels = list(range(len(E)))
        support = {sum(g*b for g,b in zip(gains,bits))
                   for bits in product((0,1),repeat=len(gains))}
        for k in range(sum(gains)+1):
            W = probe(n,E,k,labels,C,0,1)
            assert (W is not None)==(k in support)
            if W is not None:
                F = recover(n,E,k,W)
                assert sorted(v for i in F for v in E[i][:2])==list(range(n))
                assert sum(E[i][2] for i in F)==k
    n,E,C = graph([2,1,1,2],[1,1,-1,1])
    labels = list(range(len(E)))
    assert probe(n,E,3,labels,C,0,1) is None
    assert probe(n,E,3,labels,C,4,5) is not None
    print("graph targets, witnesses and failed-pivot control passed")


if __name__=="__main__":
    layers()
    coprime()
    check()
