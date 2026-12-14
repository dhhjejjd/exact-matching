"""Residue test, checked against poles.py. Python 3. Small instances only."""
from itertools import combinations
from math import prod
from poles import prime,probes,coeff,witness


def example():
    E = [None]*24
    for i,(a,b) in enumerate([(3,15),(5,9),(7,13),(21,17)]):
        u = 4*i
        # The off state uses adjacent pairs. The on state crosses only
        # for the last square, reversing its Pfaffian term sign.
        edges = [(0,1),(2,3)]+([(0,2),(1,3)] if i==3 else [(0,3),(1,2)])
        labels = [(23-d)//2 for d in (a,-a,b,-b)]
        for j,(v,w) in enumerate(edges):
            assert E[labels[j]] is None
            E[labels[j]] = (u+v,u+w,int(j==2))
    left = [i for i,e in enumerate(E) if e is None]
    for i,j in enumerate(left):
        u = 16+4*(i//4)
        v,w = [(0,1),(2,3),(0,3),(1,2)][i%4]
        E[j] = (u+v,u+w,0)
    return E


def pins(n,E,k,D,p):
    """Yield nonzero residual tests using edge indices as points."""
    for S in combinations(range(len(E)),D):
        V = {v for i in S for v in E[i][:2]}
        if len(V)!=2*D:
            continue
        ids = {v:i for i,v in enumerate(sorted(set(range(n))-V))}
        F,W = [],[]
        for j,(a,b,z) in enumerate(E):
            if a in ids and b in ids:
                F.append((ids[a],ids[b],z))
                W.append(pow(prod(j-i for i in S),-1,p))
        if coeff(n-2*D,F,k-sum(E[i][2] for i in S),W,p):
            yield S


def identity(pairs=((9,225),(25,81),(49,169),(441,289))):
    # Clear the four denominators of the paired switch ratios.
    total = [0]*5
    for S in combinations(range(4),2):
        row = [-1 if 3 in S else 1]
        for i,(a,b) in enumerate(pairs):
            v = a if i in S else b
            row = [x-v*y for x,y in zip([0]+row,row+[0])]
        total = [x+y for x,y in zip(total,row)]
    return total


if __name__=="__main__":
    E = example()
    n,k = 24,2
    p = prime(max(2*len(E),n,2))
    assert p==53
    print("integer numerator, low degree first",identity())
    assert not any(x%p for x in identity()) and any(identity())
    assert identity([(109,73),(235,1),(25,67),(165,89)])==[0]*5
    linear = list(probes(len(E),0,p))
    assert len(linear)==29 and not any(coeff(n,E,k,W,p) for W in linear)
    assert not list(pins(n,E,k,1,p))
    hits = list(pins(n,E,k,2,p))
    assert hits
    W = next(W for W in probes(len(E),1,p) if coeff(n,E,k,W,p))
    F = witness(n,E,k,(p,W))
    assert sorted(v for e in F for v in e[:2])==list(range(n))
    assert sum(z for a,b,z in F)==2
    print("linear misses",len(linear),"quadratic pin hits",len(hits),"witness verified")
    assert any(coeff(n,E,k,W,59) for W in probes(len(E),0,59))
    print("linear succeeds modulo 59")
