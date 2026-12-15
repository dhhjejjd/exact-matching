"""Two successive blossom decompositions for matching spectra (oddspan.md).
Requires foldspan.py and NetworkX. Tested with NetworkX 3.6.1.
Python 3.10+. Edge indices, integer costs, vertices range(n), no loops.
"""
from collections import Counter, defaultdict
from inspect import unwrap
from itertools import combinations, product
from random import Random
import sys

import networkx as nx
from foldspan import assign, brute, spectrum


def graph(n,edges,sign):
    """For minimization of sign times cost, keep the best parallel copy."""
    G = nx.empty_graph(n)
    for x,y,w in edges:
        if x==y:
            raise ValueError('no loops')
        if not G.has_edge(x,y) or G[x][y]['weight'] < -sign*w:
            G.add_edge(x,y,weight=-sign*w)
    return G


def optimum(G):
    M = nx.max_weight_matching(G,maxcardinality=True)
    if 2*len(M)!=len(G):
        return None
    return sum(G[x][y]['weight'] for x,y in M)


def certificate(n,edges,sign,bound):
    """Version-specific adapter, followed by independent exact verification.

    NetworkX does not return blossom duals publicly. Inspect only its
    matching routine's blossomdual at return. No source changes. A missing
    or invalid certificate raises an error, never a negative decision.
    """
    f = unwrap(nx.max_weight_matching)
    G = graph(n,edges,sign)
    V = frozenset(G)
    z = Counter()
    if sys.getprofile() is not None:
        raise RuntimeError('run outside a profiler or provide another dual adapter')

    def collect(frame,event,arg):
        if event=='return' and frame.f_code is f.__code__:
            for blossom,value in frame.f_locals['blossomdual'].items():
                if value:
                    X = frozenset(blossom.leaves())
                    if 0 in X:
                        X = V-X
                    if 1<len(X)<n-1:
                        z[X] += value

    sys.setprofile(collect)
    try:
        f(G,maxcardinality=True)
    finally:
        sys.setprofile(None)
    verify(n,edges,sign,bound,z)
    return z


def crosses(X,x,y):
    return (x in X)!=(y in X)


def verify(n,edges,sign,bound,z):
    for X,a in z.items():
        if not (X<=set(range(1,n)) and len(X)%2 and a>0 and isinstance(a,int)):
            raise ValueError('invalid odd shore or coefficient')
    if any(X&Y and X-Y and Y-X for X,Y in combinations(z,2)):
        raise ValueError('crossing shores')
    E = [(x,y,2*sign*w-sum(a for X,a in z.items() if crosses(X,x,y)))
         for x,y,w in edges]
    if sum(assign(n,E,1))+2*sum(z.values()) < 4*sign*bound:
        raise ValueError('dual bound fails on the fractional polytope')


def local_span(n,edges):
    return -sum(assign(n,edges,1))-sum(assign(n,edges,-1))


def clusters(n,edges,z,span,stats):
    """Yield (root shore, child frontier, original vertices at this node).
    Rooted connected sets in bottom-up order. Skipped children become ports.
    """
    V = frozenset(range(n))
    order = sorted([*z,V],key=lambda X:(len(X),sorted(X)))
    children = defaultdict(list)
    for X in order[:-1]:
        children[next(Y for Y in order if X<Y)].append(X)
    for top in order:
        stats['degree'] = max(stats['degree'],len(children[top])+(top!=V))
        todo = [((),tuple(children[top]),0,0)]
        while todo:
            taken,front,start,cost = todo.pop()
            stats['clusters'] += 1
            core = top-frozenset().union(*front)
            yield top,front,core
            # Include the next selected child in preorder. Earlier skipped
            # children of this state must remain on its frontier.
            for j in range(start,len(front)):
                X = front[j]
                charge = cost+z[X]
                if charge>span:
                    continue
                T = taken+(X,)
                H = graph(n,[(x,y,sum(crosses(Y,x,y) for Y in T))
                             for x,y,w in edges],-1)
                if optimum(H)<3*len(T):
                    stats['pruned'] += 1
                    continue
                todo.append((T,front[:j]+tuple(children[X])+front[j+1:],j,charge))


def subset_leaf(n,edges):
    """Forward matching DP only when n is bounded by the top span."""
    layer = {0:{0:()}}
    full = (1<<n)-1
    G = graph(n,edges,1)
    extendible = {}
    for _ in range(n//2):
        after = defaultdict(dict)
        for used,rows in layer.items():
            free = full^used
            v = (free & -free).bit_length()-1
            for i,(x,y,w) in enumerate(edges):
                mask = (1<<x)|(1<<y)
                if v in (x,y) and not mask & used:
                    key = used|mask
                    if key not in extendible:
                        R = G.subgraph([z for z in G if not (key>>z)&1])
                        extendible[key] = optimum(R) is not None
                    if not extendible[key]:
                        continue
                    dst = after[key]
                    for val,P in rows.items():
                        dst.setdefault(val+w,P+(i,))
        layer = after
    return layer.get(full,{})


def solve(n,edges,stats=None,stage=0,limit=None,provider=certificate):
    """Map every attained integer total to indices of a witnessing matching."""
    if stats is None:
        stats = Counter()
    lo = optimum(graph(n,edges,1))
    if lo is None:
        return {}
    if n==0:
        return {0:()}
    lo = -lo
    hi = optimum(graph(n,edges,-1))
    span = hi-lo
    if stage==0:
        limit = span
    assert span<=limit
    if stage==2:
        stats['leaves'] += 1
        width = local_span(n,edges)
        stats['max doubled leaf span'] = max(stats['max doubled leaf span'],width)
        assert width<=4*limit
        if n<=3*limit:
            stats['subset leaves'] += 1
            return subset_leaf(n,edges)
        return spectrum(n,edges)
    sign = 1 if stage==0 else -1
    bound = lo if stage==0 else hi
    z = provider(n,edges,sign,bound)
    if provider is not certificate:
        verify(n,edges,sign,bound,z)
    stats['lower cuts' if not stage else 'upper cuts'] += len(z)
    G = graph(n,edges,1)
    V = frozenset(G)
    # table[X][f] includes the weight and ID of the unique outgoing edge f.
    table = defaultdict(lambda:defaultdict(dict))
    conditions = {}
    for top,front,core in clusters(n,edges,z,span,stats):
        if top not in conditions:
            if top==V:
                conditions[top] = [None]
            else:
                conditions[top] = []
                for i,(x,y,w) in enumerate(edges):
                    if not crosses(top,x,y):
                        continue
                    if optimum(G.subgraph(V-top-{x,y})) is not None:
                        conditions[top].append(i)
        groups = [frozenset([v]) for v in sorted(core)] + list(front)
        if top!=V:
            groups.append(V-top)
        names = {v:i for i,X in enumerate(groups) for v in X}
        child = {v:X for X in front for v in X}
        for f in conditions[top]:
            E = []
            lifts = []
            for i,(x,y,w) in enumerate(edges):
                a,b = names[x],names[y]
                if a==b or ((x not in top or y not in top) and i!=f):
                    continue
                options = [table[child[v]][i].values() for v in (x,y) if v in child]
                for parts in product(*options):
                    P = frozenset([i]).union(*parts)
                    lifts.append(P)
                    E.append((a,b,sum(edges[j][2] for j in P)))
            out = solve(len(groups),E,stats,stage+1,limit,provider)
            for val,M in out.items():
                P = frozenset().union(*(lifts[j] for j in M))
                assert sum(edges[i][2] for i in P)==val
                assert f is None or f in P
                table[top][f][val] = P
    return {q:tuple(sorted(P)) for q,P in table[V][None].items()}


def wheel(k):
    m = 2*k+1
    E = []
    for i in range(m):
        a = 3*i
        E.extend([(a,a+1,0),(a,a+2,0),(a+1,a+2,0),
                  (a,3*m,1),(a+2,3*((i+1)%m)+1,1)])
    return 3*m+1,E


def dense(m,k):
    """m odd blocks, k hubs. All edges across different peripheral pairs."""
    E = []
    for i in range(m):
        a = 3*i
        E.extend([(a,a+1,0),(a,a+2,0),(a+1,a+2,0)])
        E.extend((a,3*m+j,1) for j in range(k))
        for j in range(i):
            E.extend((a+x,3*j+y,1) for x,y in product((1,2),repeat=2))
    return 3*m+k,E


def test_forced(stats):
    k,m = 3,9
    n,E = dense(m,k)
    V = frozenset(range(n))
    lo = (m+k)//2
    S = [frozenset(range(3*i,3*i+3)) for i in range(m)]
    H = graph(n,E,-1)
    F = H.copy()
    F.remove_edges_from((3*i+1,3*i+2) for i in range(m))
    assert nx.node_connectivity(F)>=3
    assert all(optimum(F.subgraph(V-{u,v})) is not None
               for u,v in combinations(V,2))
    assert -optimum(graph(n,E,1))==lo and optimum(H)==lo+k
    assert local_span(n,E)==m+k
    assert certificate(n,E,1,lo)==Counter(V-X if 0 in X else X for X in S)
    assert not certificate(n,E,-1,lo+k)
    # A half triangle and a half Hamiltonian cycle on the remainder.
    for i in range(m):
        cycle = []
        for h in range(k):
            cycle.append(3*m+h)
            a = 3*((i+1+2*h)%m)
            b = 3*((i+2+2*h)%m)
            cycle.extend([a,a+1,a+2])
            if h==k-1:
                for j in range(2*k+1,m):
                    c = 3*((i+j)%m)
                    cycle.extend([c+1,c,c+2])
            cycle.extend([b+1,b+2,b])
        assert sorted(cycle)==sorted(V-S[i])
        arcs = list(zip(cycle,cycle[1:]+cycle[:1]))+list(combinations(S[i],2))
        assert sum(H[x][y]['weight'] for x,y in arcs)==2*lo-1
        assert all(sum(crosses(T,x,y) for x,y in arcs)==2*(T!=S[i]) for T in S)
    # Require all possible sets of k exceptions, including all their ports.
    for T in combinations(range(m),k):
        M = [(3*i,3*m+j) for j,i in enumerate(T)]
        M.extend((3*i,3*i+1) for i in range(m) if i not in T)
        left = V-{v for e in M for v in e}
        A = F.subgraph(left)
        M.extend(nx.max_weight_matching(A,maxcardinality=True))
        assert sorted(v for e in M for v in e)==list(range(n))
        assert all(sum(crosses(S[i],x,y) for x,y in M)==1+2*(i in T) for i in range(m))
        stats['forced star sets'] += 1
    # A traversal with deliberate, falsified coefficients must be rejected.
    try:
        verify(n,E,1,lo,{})
    except ValueError:
        stats['bad dual detected'] += 1
    else:
        raise AssertionError('missing triangle charges went undetected')


def test_clusters(stats):
    # An exhaustive oracle for connected cluster generation. The graph is
    # complete and every candidate here passes the aggregate crossing test.
    n = 12
    E = [(x,y,0) for x,y in combinations(range(n),2)]
    V = frozenset(range(n))
    A,B,C = (frozenset(range(i,i+3)) for i in (1,4,7))
    z = Counter({A:1,B:1,C:1,A|B|{10}:1})
    T = nx.Graph()
    T.add_edges_from([(V,C),(V,A|B|{10}),(A|B|{10},A),(A|B|{10},B)])
    for d in range(5):
        got = [(X,frozenset(F)) for X,F,_ in clusters(n,E,z,d,Counter())]
        expected = set()
        for k in range(1,d+2):
            for K in combinations(T,k):
                if nx.is_connected(T.subgraph(K)):
                    X = max(K,key=len)
                    F = frozenset(v for u in K for v in T[u] if v<u and v not in K)
                    expected.add((X,F))
        assert len(got)==len(expected) and set(got)==expected
        stats['cluster checks'] += len(got)


def test():
    rng = Random(1381)
    stats = Counter()
    def check(n,E,provider=certificate):
        out = solve(n,E,stats,provider=provider)
        assert set(out)==brute(n,E),(n,E,out,brute(n,E))
        for q,M in out.items():
            assert sorted(x for i in M for x in E[i][:2])==list(range(n))
            assert sum(E[i][2] for i in M)==q
        stats['instances'] += 1

    for G in nx.graph_atlas_g():
        if len(G)%2==0 and len(G)<=6:
            check(len(G),[(x,y,(2*x+y)%5-2) for x,y in G.edges])
    for _ in range(95):
        n = rng.choice((6,8,10))
        E = [(i,i+1,rng.randint(-2,2)) for i in range(0,n,2)]
        E += [(x,y,rng.randint(-2,2)) for x,y in combinations(range(n),2)
              if rng.random()<0.28]
        check(n,E)
    for k in (1,2,3):
        n,E = wheel(k)
        for s in (1,-1):
            check(n,[(x,y,s*w) for x,y,w in E])
    A,B,C = (frozenset(range(i,i+3)) for i in (1,4,7))
    T = [A,B,C,A|B|{10}]
    E = [(x,y,-sum(x in X and y in X for X in T)) for x,y in combinations(range(12),2)]
    def nested(n,edges,sign,bound):
        return Counter(T) if sign==1 else certificate(n,edges,sign,bound)
    check(12,E,nested)
    assert 0<stats['subset leaves']<stats['leaves']
    test_clusters(stats)
    test_forced(stats)
    print(dict(stats))


if __name__=='__main__':
    test()

