"""Deterministic deletion representatives by column containment.
Python 3.10+, NetworkX and SymPy, beside coeffrows.py and slotpivot.py.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx
from sympy import Matrix
from slotpivot import pm, oracle
from coeffrows import rigid, sampled


def potentials(G,covered,active,X,anchor,inert):
    # Solve a_u + a_v = red(uv) on the required edges.
    idx = {v:i for i,v in enumerate(G)}
    rows = []
    for u,v,d in G.edges(data=True):
        if frozenset((u,v)) in inert:
            continue
        if ((u not in covered and v in active) or
            (v not in covered and u in active)):
            row = [0]*(len(G)+1)
            row[idx[u]] = row[idx[v]] = 1
            row[-1] = d['red']
            rows.append(row)
    if anchor:
        for x in X:
            row = [0]*(len(G)+1)
            row[idx[x]] = 1
            rows.append(row)
    a = dict.fromkeys(G,0)
    if rows:
        M,piv = Matrix(rows).rref()
        if len(G) in piv:
            return None
        for j,i in enumerate(piv):
            a[list(G)[i]] = M[j,-1]
    return a


def representatives(G,X,Y):
    """Return (names, coefficient-rank equality certified by the gauge test).
    G simple, vertices comparable, red in {0,1}. No randomized decisions.
    """
    if not pm(G):
        raise ValueError('the undeleted graph needs a perfect matching')
    X,Y = set(X),set(Y)
    basis = oracle(G)
    @lru_cache(None)
    def rank(S):
        return len(basis(X,S)[0])
    def closure(S):
        S = frozenset(S)
        return {u for u in G if rank(S|{u})==rank(S)}
    covered = closure(Y)
    active = {v for v in G if basis({v},Y)[0]}
    inert = {frozenset((u,v)) for u,v in G.edges
             if len(basis(X|Y,{u,v})[0])<=1}
    a = potentials(G,covered,active,X,False,inert)
    if a is not None:
        groups = defaultdict(set)
        for x in X:
            groups[a[x]].add(x)
        U = set()
        for group in groups.values():
            U.update(basis(group,Y)[0])
        return U,True

    # Start with enough extra columns to allow all-zero potentials.
    extra = {u for u in G if u not in covered and
             any(v in active and G[u][v]['red'] for v in G[u])}
    for u in sorted(extra):
        if potentials(G,closure(Y|(extra-{u})),active,X,True,inert) is not None:
            extra.remove(u)
    return set(basis(X,Y|extra)[0]),False


def audit(G,X,Y,rng):
    V = frozenset(G)
    @lru_cache(None)
    def costs(S):
        if not S:
            return {0}
        x = min(S)
        return {G[x][y]['red']+k for y in G[x] if y in S
                for k in costs(S-{x,y})}
    U,exact = representatives(G,X,Y)
    assert U<=X
    for j in range(1,len(Y)+1,2):
        for Z in combinations(Y,j):
            def values(T):
                return {k for x in T if x not in Z
                        for k in costs(V-set(Z)-{x})}
            assert values(X)==values(U)
    sample = sampled(G,X,Y,rng)
    assert sample is not None and len(sample)<=len(U)
    if exact:
        assert len(sample)==len(U)
    return len(U),exact


def two_blocks(p,q):
    G = nx.Graph()
    G.add_edges_from((i,p+j) for i in range(p) for j in range(p))
    t = 2*p
    G.add_edges_from((t+i,t+q+j) for i in range(q) for j in range(q))
    G.add_edges_from([(t,p),(0,t+q)])
    for u,v,d in G.edges(data=True):
        d['red'] = int(min(u,v)>=t and abs(u-v)==q)
    return G,set(range(p)),set(range(t,t+2*q))


if __name__=='__main__':
    rng = Random(815)
    counts = Counter()
    for i in range(100):
        n = 2+i%4
        G = nx.empty_graph(2*n)
        G.add_edges_from((j,j+1) for j in range(0,2*n,2))
        G.add_edges_from(e for e in combinations(G,2) if rng.random()<.45)
        for u,v in G.edges:
            G[u][v]['red'] = rng.randrange(2)
        X = set(rng.sample(list(G),n+1))
        Y = set(rng.sample(list(G),n))
        size,exact = audit(G,X,Y,rng)
        counts[exact,size<len(X)] += 1
    print('(exact rank, smaller)',counts)
    G = nx.complete_graph(4)
    G.add_edges_from([(0,4),(0,5),(4,5)])
    for u,v,d in G.edges(data=True):
        d['red'] = int({u,v}=={4,5})
    assert audit(G,{2,3},{1},rng)==(1,True)
    for p,q in [(3,4),(5,5)]:
        G,X,Y = two_blocks(p,q)
        assert rigid(G,X,Y) is None
        assert audit(G,X,Y,rng)==(1,True)
    for n in range(2,9):
        G = nx.cycle_graph(2*n)
        for u,v in G.edges:
            G[u][v]['red'] = int(min(u,v)%2==0 and abs(u-v)==1)
        assert audit(G,set(range(0,2*n,2)),{2*n-1},rng)==(n,True)
    print('block and sharp cycle checks passed')

