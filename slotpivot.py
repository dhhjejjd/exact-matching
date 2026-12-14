"""Constrained deletion slots. Finite verifier, Python 3.10+, NetworkX.
For small examples we enumerate path-matchings in the mixed-minor
oracle. The polynomial oracle in the proof uses Cunningham--Geelen.
"""
from functools import lru_cache
from itertools import combinations,product
from random import Random
from collections import Counter
import networkx as nx


def pm(G):
    return 2*len(nx.max_weight_matching(G,maxcardinality=True))==len(G)


def oracle(G):
    V = frozenset(G)
    @lru_cache(None)
    def perfect(S):
        return pm(G.subgraph(S))

    @lru_cache(None)
    def paths(A,B,R):
        if not A:
            return perfect(R)
        a = min(A)
        for u in G[a]:
            if u in B and paths(A-{a},B-{u},R):
                return True
            if u in R and paths((A-{a})|{u},B,R-{u}):
                return True
        return False

    def invminor(I,J):
        # Jacobi: complementary rows V-J and columns V-I.
        return paths(I-J,J-I,V-(I|J))

    def basis(X,Y,cap=None):
        I,J = frozenset(),frozenset()
        for x in sorted(X):
            for y in sorted(set(Y)-J):
                if invminor(I|{x},J|{y}):
                    I,J = I|{x},J|{y}
                    break
            if len(I)==cap:
                break
        return I,J
    return basis


def solve(G,D,F,d,log):
    # F[i,j] contains forbidden ordered pairs, both directions supplied.
    t = len(D)
    if not t:
        return {} if pm(G) else None
    if not F:
        H = G.copy()
        for i,X in D.items():
            H.add_node(('s',i))
            H.add_edges_from((('s',i),x) for x in X)
        M = nx.max_weight_matching(H,maxcardinality=True)
        if len(M)*2!=len(H):
            return None
        m = dict(M)|{b:a for a,b in M}
        return {i:m['s',i] for i in D}
    D = {i:set(X) for i,X in D.items()}
    H = G.copy()
    U = set(range(max(G,default=-1)+1,max(G,default=-1)+1+t))
    H.add_nodes_from(U)
    H.add_edges_from(product(U,G))
    if not pm(H):
        return None
    basis = oracle(H)
    a = min(i for i,j in F)

    def fix(i,x):
        V = {j:{y for y in Y if x!=y and (x,y) not in F.get((i,j),())}
             for j,Y in D.items() if j!=i}
        E = {e:f for e,f in F.items() if i not in e}
        z = solve(G.subgraph(set(G)-{x}).copy(),V,E,d,log)
        return None if z is None else z|{i:x}

    def exclude(i,X):
        for x in X:
            w = fix(i,x)
            if w is not None:
                return w
        D[i] -= X
        return None

    def extend(b,z):
        T = set(z.values())
        for x,y in product(D[a]-T,D[b]-T):
            if x==y:
                continue
            w = z|{a:x,b:y}
            if all((w[i],w[j]) not in bad for (i,j),bad in F.items()):
                if pm(G.subgraph(set(G)-set(w.values()))):
                    return w
        return None

    def exceptions(i,j,Y):
        bad = F.get((i,j),())
        return {x for x in D[i] if sum((x,y) in bad for y in Y)>=d}

    cols = set(U)
    tests = []
    for b in D:
        if b==a:
            continue
        V = {i:set(X) for i,X in D.items() if i not in (a,b)}
        E = {e:f for e,f in F.items() if a not in e and b not in e}
        W = []
        for _ in range(2*t*(d-1)+1):
            z = solve(G,V,E,d,log)
            if z is None:
                log['exhausted'] += 1
                for j in V:
                    w = exclude(j,D[j]-V[j])
                    if w is not None:
                        return w
                break
            w = extend(b,z)
            if w is not None:
                log['extension'] += 1
                return w
            W.append(z)
            for j,y in z.items():
                V[j].remove(y)
        else:
            log['correction'] += 1
            if V:
                log['external witnesses'] += 1
            for j in V:
                Y = {z[j] for z in W}
                cols.update(Y)
                tests.extend((j,y) for y in Y if (a,j) in F)
                for i in (a,b):
                    w = exclude(i,exceptions(i,j,Y))
                    if w is not None:
                        return w

    cells = {}
    for x in D[a]:
        sig = tuple((x,y) in F[a,j] for j,y in tests)
        cells.setdefault(sig,set()).add(x)
    for X in cells.values():
        chosen = set()
        for _ in range(t*(d-1)+1):
            I,_ = basis(X-chosen,cols)
            chosen.update(I)
            if not I:
                break
        for j in D:
            if j!=a:
                w = exclude(j,exceptions(j,a,chosen))
                if w is not None:
                    return w
        log['basis branches'] += 1
        for x in chosen:
            w = fix(a,x)
            if w is not None:
                return w
    return None


def brute(G,D,F):
    for vals in product(*D.values()):
        if len(set(vals))!=len(vals):
            continue
        z = dict(zip(D,vals))
        if any((z[i],z[j]) in bad for (i,j),bad in F.items()):
            continue
        if pm(G.subgraph(set(G)-set(vals))):
            return True
    return False


def check(G,D,F,d,log):
    z = solve(G,D,F,d,log)
    assert (z is not None)==brute(G,D,F)
    if z is not None:
        assert z.keys()==D.keys() and len(set(z.values()))==len(D)
        assert all(x in D[i] for i,x in z.items())
        assert all((z[i],z[j]) not in bad for (i,j),bad in F.items())
        assert pm(G.subgraph(set(G)-set(z.values())))


if __name__=='__main__':
    rng = Random(407)
    log = Counter()
    for trial in range(120):
        t = 2+trial%4
        n = t+4
        G = nx.empty_graph(n)
        G.add_edges_from(e for e in combinations(range(n),2) if rng.random()<.28)
        D = {i:set(rng.sample(range(n),rng.randrange(1,5))) for i in range(t)}
        F = {}
        for i,j in combinations(range(t),2):
            if trial%2==0 and (i%2 or j!=i+1):
                continue
            bad = set()
            for x,y in product(D[i],D[j]):
                if rng.random()<.4 and not any((x,v) in bad and (u,y) in bad
                                                for u,v in bad):
                    bad.add((x,y))
            F[i,j] = bad
            F[j,i] = {(v,u) for u,v in bad}
        check(G,D,F,2,log)
    # Many failed contexts with a high number of alternative outside names.
    G = nx.complete_graph(10)
    G.add_edge(10,11)
    D = {0:{10},1:{1,2},2:set(range(10)),3:set(range(10))}
    F = {(i,j):set() for i in D for j in D if i!=j}
    F[0,2] = {(10,0)}
    F[2,0] = {(0,10)}
    check(G,D,F,2,log)
    assert log['external witnesses'] and log['extension'] and log['correction'] and log['basis branches']
    print('121 comparisons',log)

