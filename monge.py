"""Finite checks for monge.md. Standard library, Python 3."""
from itertools import combinations, product
from random import Random
from collections import Counter


def inspect(C, Q):
    # Enumerate native prefix lengths directly, without merging packets.
    G = [1]
    for q in Q:
        G.append(G[-1]*q)
    best = {}
    for Y in product(*(range(len(c)+1) for c in C)):
        K = sum(g*y for g,y in zip(G,Y))
        val = sum(sum(c[:y]) for c,y in zip(C,Y))
        X = [0]
        for y,q in reversed(list(zip(Y,Q+[1]))):
            X.append(y+q*X[-1])
        X = tuple(reversed(X))
        assert X[0] == K
        if K not in best or val < best[K][0]:
            best[K] = val, []
        if val == best[K][0]:
            best[K][1].append((X,Y))
    peak = 1
    for K,(_,paths) in best.items():
        peak = max(peak,len(paths))
        assert len(paths) <= G[-1]
        # Check conditional branching against the actual packet lists.
        packets = []
        for i,c in enumerate(C):
            merged = sorted([(v,0) for v in c]+[(v,1) for v in packets])
            assert max(Counter(v for v,t in merged).values())<=2
            for x,y in paths:
                z = K//G[i]-x[i]
                L = z+y[i]
                assert sum(c[:y[i]])+sum(packets[:z]) == sum(v for v,t in merged[:L])
            for high in {x[i+1] for x,y in paths}:
                choices = {y[i] for x,y in paths if x[i+1]==high}
                assert max(choices)-min(choices)<=1
            if i<len(Q):
                q = Q[i]
                d = (K//G[i])%q
                packets = [sum(v for v,t in merged[j:j+q])
                           for j in range(d,len(merged)-q+1,q)]
                assert all(a<b for a,b in zip(packets,packets[1:]))
    return peak


def prime(n):
    from math import isqrt
    n += 1
    while any(n%d==0 for d in range(2,isqrt(n)+1)):
        n += 1
    return n


def graph():
    # Disjoint even cycles with red edges on alternate sides.
    E = []
    n = 0
    for d in [0,1,1,2,2,4,8]:
        size = 2*max(2,d)
        for i in range(size):
            a,b = sorted((n+i,n+(i+1)%size))
            if not d:
                a,b = sorted(({1:2,2:1}.get(v,v) for v in (a,b)))
            E.append((a,b,int(i%2==0 and i<2*d)))
        n += size
    # An extra edge crossing a component cut cannot occur.
    E.append((0,n-1,1))
    Random(19).shuffle(E)
    return n,E


def terms(E,U,k,sign=1,M=()):
    if not U:
        if not k:
            yield sign,M
        return
    for i,(a,b,r) in enumerate(E):
        if a==U[0] and b in U and r<=k:
            j = U.index(b)
            yield from terms(E,U[1:j]+U[j+1:],k-r,
                             sign*(-1)**(j-1),M+(i,))


def check_graph():
    n,E = graph()
    m = len(E)
    p = prime(4*m**3)
    F = list(terms(E,list(range(n)),9))
    assert F and sum(s for s,M in F)==0
    def cost(M,a):
        return sum(pow(a,i,p) for i in M)
    for a in range(p):
        low = min(cost(M,a) for s,M in F)
        S = [(s,M) for s,M in F if cost(M,a)==low]
        if len(S)<2:
            continue
        for b in range(p):
            hist = Counter()
            for s,M in F:
                hist[(1+m*(p-1))*cost(M,a)+cost(M,b)] += s
            w = min(cost(M,b) for s,M in S)
            if sum(cost(M,b)==w for s,M in S)==1:
                assert abs(hist[min(hist)])==1
                return len(F),a,b,len(S),hist[min(hist)]
    raise AssertionError


if __name__=='__main__':
    # Unconditional width two would be false.
    C = [[-1,2],[-1,0,2],[-4,-1],[-2,0,1],[2,4],[-4,0,1]]
    assert inspect(C,[2,3,3,2,3])>=2
    pool = [c for n in range(1,4) for c in combinations(range(-2,3),n)]
    print('three levels',len(pool)**3*4,
          max(inspect(C,[q,r]) for C in product(pool,repeat=3)
              for q,r in product([2,3],repeat=2)))
    rng = Random(21)
    print('six levels',max(inspect([sorted(rng.sample(range(-4,5),rng.randint(1,3)))
                                     for i in range(6)],rng.choices([2,3],k=5))
                            for _ in range(100)))
    print('graph: targets, a, b, first ties, signed minimum',check_graph())



