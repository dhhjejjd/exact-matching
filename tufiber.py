"""Exact finite tests for tufiber.md. Run beside ears.py with Python 3.10+."""
from itertools import combinations, permutations, product
from random import Random
from ears import ear_weights


def changes(p,q):
    inv = {j:i for i,j in enumerate(q)}
    left = {i for i in range(len(p)) if p[i]!=q[i]}
    while left:
        i = next(iter(left))
        t = list(p)
        while i in left:
            left.remove(i)
            t[i] = q[i]
            i = inv[p[i]]
        yield tuple(t)


def check(W,g):
    n,h = len(W),len(g)
    def cost(p):
        return sum(W[i][j] for i,j in enumerate(p))
    F = [p for p in permutations(range(n)) if all(W[i][j]!=None for i,j in enumerate(p))]
    if not F:
        return None
    A = min(F,key=cost)
    possible = {sum(g[i:j]) for i in range(h) for j in range(i+1,h+1)}|{0}
    if any(abs(cost(p)-cost(t)) not in possible for p,q in combinations(F,2)
           for t in changes(p,q)):
        return None
    D = {(i,j):W[i][A[j]]-W[i][A[i]] for i,j in permutations(range(n),2)
         if W[i][A[j]]!=None}
    lifts = [ear_weights(D,g[i],sum(g[:i])) for i in range(1,h)]+[D]
    points = {}
    for p in F:
        arcs = [(i,A.index(j)) for i,j in enumerate(p) if j!=A[i]]
        L = [0]+[sum(Z[e] for e in arcs) for Z in lifts]
        assert all((b-a)%d==0 for a,b,d in zip(L,L[1:],g))
        x = tuple((b-a)//d for a,b,d in zip(L,L[1:],g))
        assert cost(A)+sum(a*b for a,b in zip(x,g))==cost(p)
        points[p] = tuple(b-a for a,b in zip((0,)+x,x+(0,)))
    for p,q in combinations(F,2):
        for t in changes(p,q):
            delta = sorted(b-a for a,b in zip(points[p],points[t]) if a!=b)
            assert delta in ([],[-1,1])
    Y = set(points.values())
    cuts = {}
    for m in range(1,1<<(h+1)):
        S = [i for i in range(h+1) if m>>i&1]
        cuts[tuple(S)] = max(sum(y[i] for i in S) for y in Y)
    ranges = [range(min(col),max(col)+1) for col in zip(*Y)]
    feasible = {y for y in product(*ranges) if sum(y)==0 and
                all(sum(y[i] for i in S)<=rhs for S,rhs in cuts.items())}
    assert feasible==Y
    X = {tuple(sum(y[:i]) for i in range(1,h+1)) for y in Y}
    def dot(c,x):
        return sum(i*j for i,j in zip(c,x))
    bounds = [(c,max(dot(c,x) for x in X)) for c in product((-1,0,1),repeat=h)]
    box = [range(min(col),max(col)+1) for col in zip(*X)]
    assert {x for x in product(*box) if all(dot(c,x)<=z for c,z in bounds)}==X
    return len(Y)


if __name__=='__main__':
    rng = Random(42)
    scores = []
    g = [1,8,64]
    levels = [0,1,9,73]
    for _ in range(600):
        W = [[rng.choice(levels) if rng.random()<.68 else None for j in range(4)]
             for i in range(4)]
        size = check(W,g)
        if size is not None:
            scores.append(size)
    print('accepted, nonconstant, peak',len(scores),sum(i>1 for i in scores),max(scores))
    # Two overlapping choices per block of assignments, with a product across blocks.
    W = [[None]*8 for i in range(8)]
    for k in (0,4):
        for i,j in product(range(4),repeat=2):
            W[k+i][k+j] = levels[j] if i==0 else 0
    assert check(W,g)==10



