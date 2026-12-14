"""Finite checks of biparity.md, standard Python 3.10+, beside faces.py."""
from itertools import combinations, product
from math import gcd
from random import Random
from faces import parts,match


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def check(E,F,W):
    E = tuple(E)
    z = {M:tuple(sum(v[j] for i,v in enumerate(W) if M>>i&1) for j in range(2)) for M in F}
    V = set(z.values())
    D = {diff(z[M],z[N]) for M,N in combinations(F,2) if len(parts(M,N,E))==1}
    D |= {(-a,-b) for a,b in D}
    if max((abs(det(u,v)) for u,v in combinations(D,2)),default=0)!=2:
        return None
    # Membership in relative interior: strictly left of every supporting line.
    lines = [(a,d) for a in V for b in V if a!=b and
             (d:=diff(b,a)) and all(det(d,diff(v,a))>=0 for v in V)]
    B = next(iter(V))
    G = [diff(v,B) for v in V]
    idx = gcd(*(det(a,b) for a,b in combinations(G,2)))
    holes = 0
    for y in product(*(range(min(col),max(col)+1) for col in zip(*V))):
        slack = [det(d,diff(y,a)) for a,d in lines]
        if min(slack)<0:
            continue
        if min(slack)>0:
            ok = all(det(diff(y,B),v)%idx==0 for v in G)
        else:
            a,d = lines[slack.index(0)]
            j = int(d[0]==0)
            step = gcd(*(v[j]-a[j] for v in V if det(d,diff(v,a))==0))
            ok = (y[j]-a[j])%step==0
        assert ok==(y in V)
        holes += not ok
    # Check parity propagation on every small admissible row orientation.
    for a,b in product(range(-3,4),repeat=2):
        if max(abs(a*x+b*y) for x,y in D)!=1:
            continue
        i,j = next((i,j) for i,j in product(range(-3,4),repeat=2) if a*j-b*i==1)
        points = [(a*x+b*y,i*x+j*y) for x,y in V]
        for t in range(min(points)[0]+1,max(points)[0]):
            row = {s%2 for r,s in points if r==t}
            assert row
            if len(row)==1:
                assert any(len({(s-slope*r)%2 for r,s in points})==1 for slope in (0,1))
    return holes


if __name__=='__main__':
    rng = Random(39)
    rows = []
    for _ in range(1400):
        E = [e for e in combinations(range(8),2) if rng.random()<.51]
        F = list(match(list(range(8)),E))
        if not 3<=len(F)<=24:
            continue
        W = [(rng.randrange(2),rng.randrange(2)) for _ in E]
        holes = check(E,F,W)
        if holes is not None:
            rows.append(holes)
    print('accepted, with missing points',len(rows),sum(v>0 for v in rows))
    # Independent squares with steps (1,1),(1,-1) leave the center missing.
    E = [(i+k,j+k) for k in (0,4) for i,j in [(0,1),(2,3),(0,2),(1,3)]]
    F = list(match(list(range(8)),E))
    W = [(1,1)]+[(0,0)]*3+[(1,-1)]+[(0,0)]*3
    assert check(E,F,W)==1
    # One triangle of matching heights has a missing boundary midpoint.
    E = list(combinations(range(4),2))
    assert check(E,list(match(list(range(4)),E)),[(0,0),(1,0),(0,2)]+[(0,0)]*3)==1
    from itertools import permutations
    # Four options include differences a,b,b-a,b+a. Test the big-ratio lift.
    from ears import ear_weights
    for a,b in [(1,7),(2,17),(6,39),(13,101)]:
        g = gcd(a,b)
        mult = pow(a//g,-1,b//g)
        cost = [0,a,b,a+b]
        D = {(i,j):mult*cost[j] if i==0 else 0 for i,j in permutations(range(4),2)}
        Z = ear_weights(D,b,g)
        coords = set()
        for p in permutations(range(4)):
            x,r = divmod(sum(Z[i,j] for i,j in enumerate(p) if i!=j),g)
            y,t = divmod(cost[p[0]]-a*x,b)
            assert not r and not t
            coords.add((x,y))
        assert coords==set(product(range(2),repeat=2))
    E = list(combinations(range(4),2))+[(4,5),(6,7),(4,6),(5,7)]
    W = [(0,0),(1,0),(1,1)]+[(0,0)]*3+[(0,2)]+[(0,0)]*3
    assert check(E,list(match(list(range(8)),E)),W)==1

