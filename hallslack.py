"""Finite checks for hallslack.md (Python, NetworkX and SymPy).
Uses exhaustive endpoint sets and exact finite branching instead of MILP.
"""
from collections import Counter
from itertools import combinations
from random import Random

from sympy import Matrix

stats = Counter()


def repair(L, R, pairs, old):
    """All first old pairs already work. Remaining ends have no heavy symbol."""
    pairs = list(pairs)
    for j in range(old,len(pairs)):
        a,b = pairs[j]
        if L[a].isdisjoint(R[b]):
            continue
        i = next(i for i,(u,v) in enumerate(pairs)
                 if L[a].isdisjoint(R[v]) and L[u].isdisjoint(R[b]))
        u,v = pairs[i]
        pairs[i],pairs[j] = (u,b),(a,v)
        stats['switches'] += 1
        stats['switch into child'] += int(i < old)
    assert all(L[a].isdisjoint(R[b]) for a,b in pairs)
    return pairs


def split(L,R,h):
    """Disjoint classes for earlier-heavy tests already passed."""
    X = {a:v for a,v in L.items() if h not in v}
    Y = {b:v for b,v in R.items() if h not in v}
    return (({a:L[a]-{h} for a in L.keys()-X.keys()},Y),
            (X,{b:R[b]-{h} for b in R.keys()-Y.keys()}), (X,Y))


def loads(L,R):
    return Counter(h for U in (L,R) for S in U.values() for h in S)


def partitions(S):
    for k in range(len(S)+1):
        for sub in combinations(sorted(S),k):
            yield set(sub)


def restrict(A,X):
    return {a:A[a] for a in X}


def fixed(L,R,r):
    """Route these selected ends. Recurse on the first heavy symbol."""
    assert len(L) == len(R)
    q = len(L)
    C = loads(L,R)
    h = next((a for a in C if 8*r*C[a] > q),None)
    if h is None:
        return repair(L,R,list(zip(L,R)),0)
    stats['splits'] += 1
    (X,_),(_,Y),(A,B) = split(L,R,h)
    if len(X)+len(Y) > q:
        return None
    # For a fixed set of ends the residual may shrink, so here retest
    # heaviness on the residual. This checker claims no depth bound.
    for I in combinations(A,len(Y)):
        right = fixed(restrict(A,I),Y,r)
        if right is None:
            continue
        for J in combinations(B,len(X)):
            left = fixed(X,restrict(B,J),r)
            if left is None:
                continue
            rest = fixed(restrict(A,A.keys()-set(I)),restrict(B,B.keys()-set(J)),r)
            if rest is not None:
                return left+right+rest
    return None


def complete(V,blue):
    if not V:
        return True
    a = min(V)
    return any((a,b) in blue and complete(V-{a,b},blue) for b in V-{a})


def check_one(n,blue,L,R,r):
    V = set(range(n))
    def brute(W):
        if not W:
            return {0}
        a = min(W)
        out = set()
        for b in W-{a}:
            red = any(u in L and v in R and L[u].isdisjoint(R[v])
                      for u,v in ((a,b),(b,a)))
            if red or (a,b) in blue:
                values = brute(W-{a,b})
                if red:
                    out.update(x+1 for x in values)
                if (a,b) in blue:
                    out.update(values)
        return out

    got = set()
    for X in partitions(L):
        q = len(X)
        if q > n//2 or q in got:
            continue
        for Y in combinations(R.keys()-X,q):
            if not complete(V-X-set(Y),blue):
                continue
            M = fixed(restrict(L,X),restrict(R,Y),r)
            if M is not None:
                assert len(M) == q
                assert sorted(a for a,b in M) == sorted(X)
                assert sorted(b for a,b in M) == sorted(Y)
                assert all(L[a].isdisjoint(R[b]) for a,b in M)
                got.add(q)
                break
    assert got == brute(V)
    stats['targets'] += n//2+1


def test_swaps(rng):
    # Empty-residual endpoints may need to borrow partners from a child.
    for r in (1,2,3):
        q = 16*r
        for _ in range(40):
            L = {i:{('a',i,j) for j in range(r)} for i in range(q)}
            R = {i:{('b',i,j) for j in range(r)} for i in range(q)}
            for i in range(q-1):
                L[i] = {'H'}
            L[q-1] = R[q-1] = {'c'}
            R[rng.randrange(q-1)].add('d')
            C = loads(L,R)
            assert all(4*r*C[h] <= q for h in C if h != 'H')
            out = repair(L,R,list(zip(range(q),range(q))),q-1)
            assert sorted(a for a,b in out) == sorted(b for a,b in out) == list(range(q))
        for _ in range(30):
            L = {i:{j*q+i for j in range(r)} for i in range(q)}
            R = {i:set(L[i]) for i in L}
            assert max(loads(L,R).values())*4*r <= q
            repair(L,R,list(zip(L,R)),0)


def check_faces():
    # Two interchangeable demand-two nodes, four originals, two extra
    # originals. Enumerate compressed matchings, then their exact exposed faces.
    n = 6
    edges = list(combinations(range(n),2)) + [(i,j) for i in range(n) for j in (6,7)]
    pts = []
    for X in combinations(range(n),2):
        for Y in combinations(set(range(n))-set(X),2):
            used = {(i,6) for i in X} | {(i,7) for i in Y}
            used.add(tuple(sorted(set(range(n))-set(X)-set(Y))))
            pts.append(tuple(int(e in used) for e in edges))
    rng = Random(325)
    for _ in range(120):
        w = [rng.randint(-2,2) for e in edges]
        costs = [sum(a*b for a,b in zip(x,w)) for x in pts]
        F = [x for x,c in zip(pts,costs) if c == max(costs)]
        if len(F) < 2:
            continue
        d = Matrix([[a-b for a,b in zip(x,F[0])] for x in F[1:]]).rank()
        for v in (6,7):
            changed = sum(len({x[i] for x in F}) > 1 for i,e in enumerate(edges) if v in e)
            assert changed <= 4*d
            stats['sharp four'] += int(d == 1 and changed == 4)
        stats['faces'] += 1


def small_obstruction():
    # Blue identities, red cross edges, one pair required. An equal mixture
    # of the two endpoint choices satisfies the fractional Hall inequalities.
    L = {0:{0},1:{1}}
    R = {2:{0},3:{1}}
    for i in range(2):
        assert complete(set(range(4))-{i,i+2},{(0,2),(1,3)})
        assert fixed(restrict(L,{i}),restrict(R,{i+2}),1) is None
    assert all(sum(int(h in T[v]) for T in (L,R) for v in T) == 2 for h in (0,1))
    check_one(4,{(0,2),(1,3)},L,R,1)


def check_certificates():
    # A finite projection model. Choose a probability vector on m symbols.
    # Its weighted mean must be an integer, with each capped mass <=1/8.
    # Positions are in eighths. The extremes fill symbols in sorted order.
    rng = Random(327)
    for _ in range(160):
        m = rng.randrange(8,25)
        pos = sorted(rng.randrange(-2,11) for _ in range(m))

        def feasible(H):
            units = [p for j,p in enumerate(pos)
                     for _ in range(1 if j in H else 8)]
            return -(-sum(units[:8])//64) <= sum(units[-8:])//64

        H = set(range(m))
        if feasible(H):
            continue
        for h in range(m):
            if not feasible(H-{h}):
                H.remove(h)
        assert not feasible(H) and all(feasible(H-{h}) for h in H)
        assert len(H) <= 2*8
        stats['finite cores'] += 1


def test():
    rng = Random(1226)
    for n in (4,6,8):
        for _ in range(70):
            r = rng.choice([1,2,3])
            blue = {e for e in combinations(range(n),2) if rng.random() < .34}
            def shore():
                return {i:set(rng.sample(range(6),rng.randrange(r+1)))
                        for i in range(n) if rng.random() < .76}
            check_one(n,blue,shore(),shore(),r)
    test_swaps(rng)
    check_faces()
    small_obstruction()
    check_certificates()
    print(dict(stats))


if __name__ == '__main__':
    test()
