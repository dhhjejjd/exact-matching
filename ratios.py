"""Test diagonal motion via fundamental row circuits.
Python 3.10+, NetworkX, SymPy, beside motion.py and slotpivot.py.
Integer cost attribute 'red'. None status means inconclusive.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx
from slotpivot import pm, oracle


def recognize(G,X,Y):
    X,Y,V = map(frozenset,(X,Y,G))
    if not pm(G):
        raise ValueError('perfect matching required')
    basis = oracle(G)
    I,_ = basis(X,Y)
    principal = (len(basis(I,I)[0])==len(I) and
                 len(basis(X,Y|I)[0])==len(I))

    @lru_cache(None)
    def factors(S):
        # Allowed edge components of a matchable induced subgraph.
        H = nx.Graph()
        H.add_nodes_from(S)
        for u,v in G.subgraph(S).edges:
            if pm(G.subgraph(S-{u,v})):
                H.add_edge(u,v)
        return frozenset(map(frozenset,nx.connected_components(H)))

    @lru_cache(None)
    def cost(S):
        H = G.subgraph(S).copy()
        def opt(sign):
            for u,v,d in H.edges(data=True):
                d['obj'] = sign*d['red']
            M = nx.max_weight_matching(H,maxcardinality=True,weight='obj')
            assert 2*len(M)==len(H)
            return sum(H[u][v]['red'] for u,v in M)
        lo,hi = opt(-1),opt(1)
        return lo if lo==hi else None

    def iso(S):
        return not basis(S,S)[0]

    def columns(Z):
        r = len(Z)-1
        _,C = basis(Z,Y)
        if iso(Z) or iso(C):
            return C
        # Any new columns in the original span work on this circuit.
        covered = {v for v in V if len(basis(Z,Y|{v})[0])==r}
        for v in sorted(covered):
            pool = {u for u in covered if not basis({v},{u})[0]}
            _,C = basis(Z,pool)
            if len(C)==r and iso(C):
                return C
        return None

    constraints = nx.DiGraph()
    constraints.add_nodes_from(X)
    unknown = False
    for x in sorted(X-I):
        D = frozenset(i for i in I if len(basis((I-{i})|{x},Y)[0])==len(I))
        if not D:
            continue
        Z = D|{x}
        if principal:
            H = V-I
        else:
            C = columns(Z)
            if C is None:
                unknown = True
                continue
            assert not (Z&C)
            H = V-D-C
        den = factors(H)
        for i in D:
            num = factors((H-{x})|{i})
            if any(cost(S) is None for S in num^den):
                return False,None
            diff = sum(cost(S) for S in num-den)-sum(cost(S) for S in den-num)
            constraints.add_edge(i,x,d=diff)
            constraints.add_edge(x,i,d=-diff)
    a = {}
    for root in X:
        if root in a:
            continue
        a[root] = 0
        for i,j in nx.bfs_edges(constraints,root):
            a[j] = a[i]+constraints[i][j]['d']
    if any(a[j]-a[i]!=d['d'] for i,j,d in constraints.edges(data=True)):
        return False,None
    if unknown:
        return None,None
    groups = defaultdict(set)
    for i in X:
        groups[a[i]].add(i)
    U = set()
    for rows in groups.values():
        U.update(basis(rows,Y)[0])
    return True,U


def exhaustive(G,X,Y):
    # Independent Jacobi complementary determinants, including signs.
    from itertools import permutations
    V = set(G)
    @lru_cache(None)
    def minor(I,C):
        L = sorted(V-set(C))
        terms = Counter()
        for P in permutations(sorted(V-set(I))):
            if all(G.has_edge(i,j) for i,j in zip(L,P)):
                parity = sum(i>j for i,j in combinations(P,2))
                parity += sum(i>j for i,j in zip(L,P))
                mon = tuple(sorted(tuple(sorted(e)) for e in zip(L,P)))
                terms[mon] += (-1)**parity
        return {m:c for m,c in terms.items() if c}

    for r in range(min(len(X),len(Y)),-1,-1):
        for C in combinations(sorted(Y),r):
            P = {I:minor(I,C) for I in combinations(sorted(X),r) if minor(I,C)}
            if P:
                break
        if P:
            break
    def wt(m):
        return sum(G[u][v]['red'] for u,v in m)
    def prod(p,q):
        low = min(map(wt,p))
        terms = Counter()
        for u,i in p.items():
            for v,j in q.items():
                terms[wt(u)-low,tuple(sorted(u+v))] += i*j
        return {m:c for m,c in terms.items() if c}
    base = next(iter(P.values()))
    equations = []
    for I,p in P.items():
        if prod(p,base)!=prod(base,p):
            return False,r
        equations.append([1]+[int(i in I) for i in sorted(X)]+[min(map(wt,p))])
    from sympy import Matrix
    A = Matrix(equations)
    return A.rank()==A[:,:-1].rank(),r


if __name__=='__main__':
    from coeffrows import sampled,rigid
    from motion import representatives
    rng = Random(98)
    stats = Counter()
    for trial in range(180):
        n = 4+2*(trial%3)
        G = nx.Graph()
        G.add_edges_from((i,i+1) for i in range(0,n,2))
        bip = trial%2==0
        G.add_edges_from((i,j) for i,j in combinations(range(n),2)
                         if (not bip or i%2!=j%2) and rng.random()<.62)
        for i,j in G.edges:
            G[i][j]['red'] = rng.randrange(2)
        X = set(rng.sample(range(n),n//2+1))
        Y = set(rng.sample(range(n),rng.randint(1,n//2)))
        exact,r = exhaustive(G,X,Y)
        status,U = recognize(G,X,Y)
        if bip or r<=1:
            assert status is not None
        if status is not None:
            assert status==exact
        if status:
            assert len(U)==len(sampled(G,X,Y,rng))
        stats[bip,status] += 1
        if trial%3:
            exact,_ = exhaustive(G,X,X)
            status,U = recognize(G,X,X)
            assert status==exact
            if status:
                assert len(U)==len(sampled(G,X,X,Random(trial)))
            stats['principal',status] += 1
    print('(bipartite generator, diagonal decision)',stats)

    G = nx.Graph()
    G.add_weighted_edges_from([(0,1,0),(0,11,0),(1,7,1),(2,3,0),(2,9,1),
        (4,5,0),(4,8,1),(4,10,1),(5,9,0),(6,7,1),(7,11,0),(8,9,0),
        (8,10,0),(10,11,1)],weight='red')
    X,Y = {3,5,8},{6}
    assert rigid(G,X,Y) is None
    assert representatives(G,X,Y)==({3,5},False)
    status,U = recognize(G,X,Y)
    assert status and len(U)==1
    for x in X:
        H = G.subgraph(set(G)-{6,x})
        edges = list(H.edges)
        costs = sorted(sum(G[i][j]['red'] for i,j in M)
                       for M in combinations(edges,5) if len(set(sum(M,())))==10)
        print('deleting',x,6,costs)
        assert costs==[1,2]

