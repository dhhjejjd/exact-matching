"""Simultaneous deletion representatives. Python 3.10+, NetworkX, SymPy.
Vertices numbered 0,...,2n-1. Costs are edge attributes 'red' in {0,1}.
"""
from functools import lru_cache
from itertools import combinations
from random import Random, SystemRandom
from sympy import Matrix
import networkx as nx
from slotpivot import oracle, pm


def pivots(G,X,Y):
    if not pm(G):
        raise ValueError('the undeleted graph needs a perfect matching')
    _,C = oracle(G)(X,Y)
    return sorted(C)


def sampled(G,X,Y,rng=None,error_bits=40):
    """Monte Carlo. None means a singular sample; a returned subset can
    lose support on a bad sample. Reuse the same edge draws at every t.
    """
    X = sorted(X)
    C = pivots(G,X,Y)
    if not C:
        return set()
    n = len(G)//2
    rng = SystemRandom() if rng is None else rng
    bound = (1<<error_bits)*(n*n+len(X)*(n-1))
    draws = [(i,j,rng.randrange(1,bound+1),d['red']) for i,j,d in G.edges(data=True)]
    parts = []
    for t in range(1,n+1):
        A = Matrix.zeros(2*n)
        for i,j,c,b in draws:
            A[i,j] = c*t**b
            A[j,i] = -A[i,j]
        if A.det()==0:
            return None
        parts.append(A.inv().extract(X,C))
    block = Matrix.hstack(*parts)
    return {X[i] for i in block.T.rref()[1]}


def rigid(G,X,Y):
    """Deterministic. Return None if no entirely rigid basis exists.
    None profiles are wildcards when building compatible row classes.
    """
    rank = len(pivots(G,X,Y))
    basis = oracle(G)
    profiles = {}
    for y in sorted(Y):
        col = {}
        for x in sorted(X):
            if x==y:
                continue
            H = G.subgraph(set(G)-{x,y}).copy()
            vals = []
            for sign in (1,-1):
                for u,v,d in H.edges(data=True):
                    d['obj'] = sign*d['red']
                M = nx.max_weight_matching(H,maxcardinality=True,weight='obj')
                if 2*len(M)!=len(H):
                    break
                vals.append(sum(H[u][v]['red'] for u,v in M))
            if vals:
                if vals[0]!=vals[1]:
                    break
                col[x] = vals[0]
        else:
            profiles[y] = col
    C,_ = basis(set(profiles),X)
    if len(C)!=rank:
        return None
    cells = []
    for x in sorted(X):
        row = {y:profiles[y][x] for y in C if x in profiles[y]}
        for profile,group in cells:
            if all(profile.get(y,j)==j for y,j in row.items()):
                profile.update(row)
                group.add(x)
                break
        else:
            cells.append((row,{x}))
    out = set()
    for _,group in cells:
        out.update(basis(group,C)[0])
    return out


def audit(G,X,Y,rng):
    @lru_cache(None)
    def costs(S):
        if not S:
            return {0}
        x = min(S)
        return {j+G[x][y]['red'] for y in G[x] if y in S
                for j in costs(S-{x,y})}
    def possible(names,Z):
        return {j for x in names-Z for j in costs(frozenset(G)-Z-{x})}
    U = sampled(G,X,Y,rng)
    D = rigid(G,X,Y)
    assert U is not None and U<=X
    for size in range(1,len(Y)+1,2):
        for names in combinations(Y,size):
            Z = set(names)
            want = possible(X,Z)
            assert possible(U,Z)==want
            if D is not None:
                assert D<=X and possible(D,Z)==want
    return len(U),None if D is None else len(D)


if __name__=='__main__':
    rng = Random(365)
    hit = reduced = 0
    for i in range(120):
        n = 2+i%4
        G = nx.empty_graph(2*n)
        G.add_edges_from((j,j+1) for j in range(0,2*n,2))
        G.add_edges_from(e for e in combinations(G,2) if rng.random()<.3)
        for u,v in G.edges:
            G[u][v]['red'] = 0 if i%7==0 else rng.randrange(2)
        X = set(rng.sample(list(G),n+1))
        Y = set(rng.sample(list(G),n))
        u,d = audit(G,X,Y,rng)
        hit += d is not None
        reduced += u<len(X)
    print('random graphs, rigid accepted, sampled smaller:',120,hit,reduced)
    for n in range(2,10):
        G = nx.cycle_graph(2*n)
        for u,v in G.edges:
            G[u][v]['red'] = int(min(u,v)%2==0 and abs(u-v)==1)
        X,Y = set(range(0,2*n,2)),{2*n-1}
        assert len(pivots(G,X,Y))==1
        assert audit(G,X,Y,rng)==(n,n)
    print('sharp cycles passed')

