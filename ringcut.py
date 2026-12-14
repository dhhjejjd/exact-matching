"""Exact finite checks for ringcut.md (Python 3, standard library)."""
from itertools import combinations_with_replacement
from random import Random


def cubes():
    checked = missing = 0
    for n in range(1,7):
        for weights in combinations_with_replacement(range(1,8),n):
            S = {0}
            edges = []
            for i,w in enumerate(weights):
                T = {0}
                for j,v in enumerate(weights):
                    if i!=j:
                        T |= {x+v for x in T}
                edges.extend((x,x+w) for x in T)
                S |= {x+w for x in S}
            for k in range(1,sum(weights)):
                checked += 1
                if k in S:
                    continue
                missing += 1
                assert max(v-u for u,v in edges if u<k<v)==max(weights)
                if max(weights)<=2:
                    assert set(weights)=={2}
    return checked,missing


def count(p):
    assert sorted(p)==list(range(len(p)))
    return sum(i!=v for i,v in enumerate(p))


def check(n,d,rng):
    k = n//2
    order = rng.sample(range(n),n)
    p = list(range(n))
    for i,j in zip(order[:k:2],order[1:k:2]):
        p[i],p[j] = j,i
    bad = {(i,i) for i in order[:n//32]}
    for _ in range(n*n//5000):
        i,j = rng.sample(range(n),2)
        if p[i]!=j:
            bad.add((i,j))
    assert all((i,j) not in bad for i,j in enumerate(p))
    good = {i for i in range(n) if max(sum((i,j) in bad for j in range(n) if j!=i),
                                       sum((j,i) in bad for j in range(n) if j!=i))<=n//32}
    free = good & set(order[k:])
    for _ in range(d):
        U = {i for i in range(n) if p[i]!=i}
        inv = {p[i]:i for i in U}
        i = next(i for i in U if (i,i) not in bad and inv[i] in good and p[i] in good)
        a,b = inv[i],p[i]
        j = next(j for j in U-{i,a,b} if p[j]!=a and (a,p[j]) not in bad and (j,b) not in bad)
        p[a],p[j],p[i] = p[j],b,i
        assert all((x,y) not in bad for x,y in enumerate(p))
    assert count(p)==k-d
    def take(before=(),after=()):
        v = next(v for v in free if all((u,v) not in bad for u in before)
                 and all((v,u) not in bad for u in after))
        free.remove(v)
        return v
    b = n//32
    blocks = []
    last = []
    # Scalar arc increments, all strictly positive on off-diagonal edges.
    C = {(u,v):rng.randint(1,10) for u in free for v in free if u!=v}
    def cost(path):
        return sum(C[u,v] for u,v in zip(path,path[1:]))
    def flip(cycle):
        q = p.copy()
        assert len(set(cycle))==len(cycle)>=2*d
        for u,v in zip(cycle,cycle[1:]+cycle[:1]):
            assert (u,v) not in bad and p[u]==u
            q[u] = v
        assert count(q)>=k+d
        return cost(cycle+[cycle[0]])
    for _ in range(b):
        s,t = take(last),take()
        last = [t]
        V = []
        before = free.copy()
        for j in range(2*d):
            V.append(take([s]+V[-1:],[t]+(V[:1] if j==2*d-1 else [])))
        flip(V)
        pairs = [([s,i,t],[s,i,j,t]) for i,j in zip(V,V[1:]+V[:1])]
        assert sum(cost(y)-cost(x) for x,y in pairs)==cost(V+[V[0]])
        X,Y = next(pair for pair in pairs if cost(pair[0])!=cost(pair[1]))
        free.update(before-set(Y))
        blocks.append(sorted((X,Y),key=cost))
    tail = []
    for j in range(2*d):
        tail.append(take(tail[-1:] or last,[blocks[0][0][0]] if j==2*d-1 else []))
    seq = [flip(sum([pair[int(i<t)] for i,pair in enumerate(blocks)],[])+tail)
           for t in range(b+1)]
    assert all(u<v for u,v in zip(seq,seq[1:]))
    return b


if __name__=='__main__':
    print('cube targets and holes',cubes())
    rng = Random(6)
    for n in (128,256,512):
        print(n,[check(n,d,rng) for d in (1,2,n//32)])

