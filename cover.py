"""Finite checks for cover.md. Use direct enumeration, not the hidden cover,
to verify the output of a deterministic two-weight list."""
from itertools import combinations,permutations,product
from math import isqrt,comb


def prime_gt(n):
    p = n+1
    while any(p%i==0 for i in range(2,isqrt(p)+1)):
        p += 1
    return p


def weights(m,b,s):
    """Blind two-stage list on m ordered edges with bounds b,s."""
    p = prime_gt(max(1,(m-1)*b))
    q = prime_gt(max(1,(m-1)*comb(s,2)))
    radix = 1+m*(q-1)
    for a in range(p):
        u = [pow(a,i,p) for i in range(m)]
        for c in range(q):
            yield [radix*w+pow(c,i,q) for i,w in enumerate(u)]


def find(M,m,b,s):
    for j,w in enumerate(weights(m,b,s),1):
        scores = [sum(w[i] for i in F) for F in M]
        if scores.count(min(scores))==1:
            return j
    raise AssertionError("list exhausted")


def build(t):
    E = []
    n = 6
    for i,j in product(range(3),repeat=2):
        u = i
        for h in range(t):
            v = 3+j if h==t-1 else n
            if h<t-1:
                n += 1
            for z in range(2):
                E.extend([(u,n,z),(n,n+1,0),(n+1,v,0)])
                n += 2
            if h<t-1:
                E.append((v,n,0))
                u = n
                n += 1
    return n,E


def enumerate_pm(n,E,k):
    adj = [[] for _ in range(n)]
    for e,(a,b,_) in enumerate(E):
        adj[a].append((b,e))
        adj[b].append((a,e))
    def go(U,F,r):
        if not U:
            if r==0:
                yield F
            return
        a = min(U,key=lambda x:sum(y in U for y,e in adj[x]))
        for b,e in adj[a]:
            if b in U and E[e][2]<=r:
                yield from go(U-{a,b},F+[e],r-E[e][2])
    return list(go(set(range(n)),[],k))


def check():
    # Every signing of the nine macro entries has both signs on S3.
    for signs in product([0,1],repeat=9):
        values = set()
        for p in permutations(range(3)):
            values.add((sum(a>b for a,b in combinations(p,2))+
                        sum(signs[3*i+j] for i,j in enumerate(p)))%2)
        assert len(values)==2
    for t in (2,4):
        n,E = build(t)
        M = enumerate_pm(n,E,3*t//2)
        assert len(M)==6*comb(3*t,3*t//2)
        b = 6*comb(3*t,2)
        print(t,n,len(M),find(M,len(E),b,6))
    # For t=2 collect all directed differences up to reversal.
    n,E = build(2)
    M = enumerate_pm(n,E,3)
    primitive = {}
    for F,G in combinations(M,2):
        X,Y = set(F)-set(G),set(G)-set(F)
        V = {v for e in X for v in E[e][:2]}
        A = {v:set() for v in V}
        for e in X|Y:
            a,b,_ = E[e]
            A[a].add(b)
            A[b].add(a)
        todo = {min(V)}
        seen = set()
        while todo:
            u = todo.pop()
            seen.add(u)
            todo.update(A[u]-seen)
        if seen==V:
            key = tuple(sorted([tuple(sorted(X)),tuple(sorted(Y))]))
            primitive[key] = (len(X)-1)%2
    # Traverse the paths in bipartition order: a single exchange with
    # l edges on each side reverses determinant sign iff l is even.
    for seed in range(32):
        mask = [((e+13)*(seed+5)**3 % 101)%2 for e in range(len(E))]
        count = sum((p+sum(mask[e] for side in key for e in side))%2
                    for key,p in primitive.items())
        assert count>=comb(2,1)**4
    print("512 macro signings and 32 expanded signings passed")


if __name__=="__main__":
    check()
