"""Deterministic representative bases, see detbasis.md.
Python >=3.10, NetworkX. Local pencil.endpoint is a small exponential
reference backend. Supply a weighted even-factor backend for scale.
"""
from itertools import combinations
import networkx as nx
from axes import split
from pencil import pm, eligible, endpoint, symbolic
from rootsafe import Lines, coprime, transform
from poleflag import pf, merge
from starweb import edge, independent, entry, invert, P


def det(A):
    ans = 1
    for j in range(len(A)):
        i = next((i for i in range(j,len(A)) if A[i][j]),None)
        if i is None:
            return 0
        if i!=j:
            ans = -ans
            A[j],A[i] = A[i],A[j]
        ans = ans*A[j][j]%P
        a = pow(A[j][j],-1,P)
        for i in range(j+1,len(A)):
            r = a*A[i][j]%P
            if r:
                A[i] = [(x-r*y)%P for x,y in zip(A[i],A[j])]
    return ans


def extreme(G,Y,U,c,backend):
    """Remove edges, retaining a minimum-charge factor."""
    E = sorted(edge(*e) for e in G.edges)
    D = {i for i in U if any(G[i][j]['red']==c for j in set(G[i])-Y)}
    cost = backend(G,Y,c,D)
    H = G.copy()
    for i,j in E:
        H.remove_edge(i,j)
        if backend(H,Y,c,D)!=cost:
            H.add_edge(i,j,red=G[i][j]['red'])
    # Recover the heads on the remaining forest.
    R = sorted(set(G)-Y)
    C = set()
    for S in nx.connected_components(H):
        if len(S)==1:
            continue
        if not S & Y:
            assert len(S)==2
            C.update(S)
        else:
            a, = [v for v in S-Y if H.degree(v)==1]
            C.update(S-{a})
    assert len(C)==len(R)
    q = sorted(C)
    # Interpolate in t-c, taking the coefficient at the optimum.
    def test(a):
        def val(i,j,t):
            return entry(a,i,j)*(1 if j in U else t-G[i][j]['red'])%P if G.has_edge(i,j) else 0
        return sum(v*det([[val(i,j,t+c) for j in q] for i in R])
                   for t,v in enumerate(transform(len(R))[cost],1))%P
    w = {e:int(H.has_edge(*e)) for e in E}
    assert test(w)
    return w,test,2


def realize(G,Y,U,backend=endpoint):
    """One eligible query. Use full components and exposing deletions."""
    assert set(U)<=eligible(G,Y) and pm(G)
    E = sorted(edge(*e) for e in G.edges)
    L = Lines(E,{e:G.edges[e]['red'] for e in E})
    V = set(G)
    graphs = [(V,E)]
    for y in sorted(Y):
        for i in sorted(V-{y}):
            W = V-{i,y}
            if pm(G.subgraph(W)):
                graphs.append((W,E))
    w,atoms = L.solve(graphs)
    def roots(a):
        if not all(a.values()):
            return False
        polys = []
        for F in atoms:
            f = L.poly(F,a)
            if not f[0] or not f[-1]:
                return False
            if not coprime(f,[j*f[j]%P for j in range(1,len(f))]):
                return False
            if any(not coprime(f,g) for g in polys):
                return False
            polys.append(f)
        return True
    D = len(E)+sum(2*L.gap(F)+2 for F in atoms)
    D += sum(L.gap(F)+L.gap(J) for F,J in combinations(atoms,2))
    M = {edge(*e) for e in nx.max_weight_matching(G,maxcardinality=True)}
    tests = [(w,roots,D),({e:int(e in M) for e in E},lambda a:pf(V,a),1)]
    tests.extend(extreme(G,Y,U,c,backend) for c in (0,1))
    return merge(tests)


def lift(G,Y,U,backend):
    H,Z,D = split(G,Y,U)
    w = realize(H,Z,D,backend)
    def half(i,c):
        if i not in U:
            return (i,0),1
        s = (i,c)
        return s,(2*c-1)*pow(entry(w,s,(i,2)),-1,P)%P
    a = {}
    for i,j in G.edges:
        c = G[i][j]['red']
        u,x = half(i,c)
        v,y = half(j,c)
        a[edge(i,j)] = x*y*w[edge(u,v)]%P
    assert pf(G,a)
    return a


def krylov(G,Y,a,U=()):
    """Krylov columns of inputs Y and optionally axes U."""
    n = len(G)
    V = sorted(G)
    A = [[entry(a,i,j) for j in V] for i in V]
    B = invert(A)
    R = [[entry(a,i,j) if G.has_edge(i,j) and G[i][j]['red'] else 0
          for j in V] for i in V]
    def mv(M,x):
        return [sum(u*v for u,v in zip(row,x))%P for row in M]
    cols = [[row[V.index(j)] for row in B] for j in sorted(Y)]
    cols.extend([int(i==j) for i in V] for j in sorted(U))
    out = [[] for _ in V]
    for _ in V:
        for x in cols:
            for i,c in enumerate(x):
                out[i].append(c)
        cols = [mv(B,mv(R,x)) for x in cols]
    return dict(zip(V,out))


def basis(rows,U):
    names = sorted(set(rows)-set(U))
    return [names[i] for i in independent([rows[j] for j in names])]


def realize_list(G,Y,omits,backend=endpoint):
    """Simultaneously realize the specified ranks on the original graph."""
    good = eligible(G,Y)
    n = len(G)
    tests = []
    points = {}
    def point(S):
        if S not in points:
            if S<=good:
                a = realize(G,Y,S,backend)
            else:
                a = lift(G,Y,S,backend)
            points[S] = a
        return points[S]
    for U in map(frozenset,omits):
        assert len(U-good)<=1
        S = U & good
        a = point(S)
        if S!=U:
            f = len(basis(krylov(G,Y,a,S),()))
            b = point(U)
            g = len(basis(krylov(G,Y,b,U),()))
            if g>f:
                # Realize both closure ranks before using the projection formula.
                def closure(T,k):
                    return lambda w:pf(G,w) and len(basis(krylov(G,Y,w,T),()))>=k
                a = merge([(a,closure(S,f),1+n**3),(b,closure(U,g),1+n**3)])
        h = len(basis(krylov(G,Y,a),U))
        def test(w,U=U,h=h):
            return pf(G,w) and len(basis(krylov(G,Y,w),U))>=h
        tests.append((a,test,1+n**3))
    return merge(tests)


def repair(rows,S,B):
    names = set(B)
    for b in B:
        other = [rows[i] for i in B if i!=b]
        for x in sorted(set(rows)-set(S)-set(B)):
            if len(independent(other+[rows[x]]))==len(B):
                names.add(x)
                break
    return names


def recolor(G,Y,U,exempt=()):
    """Find a bounded integer potential by threshold 2-SAT.
    Edges internal to Y are left unchanged.
    """
    B = 2*len(G)+1
    F = nx.DiGraph()
    # Literal (i,t,True) means p_i >= t.
    def neg(a):
        i,t,v = a
        return i,t,not v
    def clause(a,b):
        F.add_edge(neg(a),b)
        F.add_edge(neg(b),a)
    def ge(i,t):
        return i,min(B+1,max(-B,t)),True
    def unit(a):
        clause(a,a)
    for i in G:
        unit(ge(i,-B))
        unit(neg(ge(i,B+1)))
        for t in range(-B,B+1):
            clause(neg(ge(i,t+1)),ge(i,t))
        if i not in U:
            unit(ge(i,0))
            unit(neg(ge(i,1)))
    for i,j in G.edges:
        if i in Y and j in Y:
            continue
        w = G[i][j]['red']
        for t in range(-B,B+1):
            clause(neg(ge(i,t)),neg(ge(j,2-w-t)))
            clause(ge(i,t+1),ge(j,-w-t))
    for u in set(U)-set(exempt):
        L = list(set(G[u])-Y)
        if not L:
            continue
        i = L[0]
        for j in L[1:]:
            for v,w in ((i,j),(j,i)):
                c = G[u][v]['red']-G[u][w]['red']
                for t in range(-B,B+1):
                    clause(neg(ge(v,t)),ge(w,t+c))
    D = nx.condensation(F)
    idx = D.graph['mapping']
    order = {v:i for i,v in enumerate(nx.topological_sort(D))}
    if any(idx[a]==idx[neg(a)] for a in F):
        return None
    def yes(a):
        return order[idx[a]]>order[idx[neg(a)]]
    p = {i:max(t for t in range(-B,B+1) if yes(ge(i,t))) for i in G}
    H = G.copy()
    for i,j in H.edges:
        if i not in Y or j not in Y:
            H[i][j]['red'] += p[i]+p[j]
            assert H[i][j]['red'] in (0,1)
    assert set(U)-set(exempt)<=eligible(H,Y)
    return H,p


def gauge_checks():
    from itertools import product
    count = 0
    G = nx.complete_graph(4)
    Y = {0,1}
    U = {1,2,3}
    for colors in product(range(2),repeat=6):
        for e,c in zip(G.edges,colors):
            G.edges[e]['red'] = c
        def ok(p):
            def w(i,j):
                return G[i][j]['red']+p[i]+p[j]
            if not all(0<=w(i,j)<=1 for i,j in G.edges if {i,j}-Y):
                return False
            return all(len({w(i,j) for j in set(G[i])-Y})<=1 for i in U)
        got = recolor(G,Y,U)
        # Each vertex has distance at most two from 0 after ignoring Y-Y.
        assert (got is not None)==any(ok((0,)+x) for x in product(range(-2,3),repeat=3))
        if got is not None:
            H,p = got
            assert ok(p)
            assert symbolic(G,Y,U)==symbolic(H,Y,U)
            count += 1
    print('K4 admissible colorings out of 64',count)


def tests():
    from axes import projected
    def check(G,Y,S):
        U = [S]+[S|{v} for v in set(G)-S]
        a = realize_list(G,Y,U)
        rows = krylov(G,Y,a)
        B = basis(rows,S)
        T = repair(rows,S,B)
        assert len(T)<=2*len(B)
        for A in U:
            h = len(basis(rows,A))
            assert h==symbolic(G,Y,A)==projected(G,Y,A,endpoint)
            assert len(independent([rows[i] for i in T-A]))==h
        print('inputs, omitted, rank, retained, queries',sorted(Y),sorted(S),len(B),len(T),len(U))
    for G,Y,S in [(nx.complete_graph(4),{0},set()),
                  (nx.cycle_graph(4),{0},set()),
                  (nx.complete_graph(4),{0,2},{1}),
                  (nx.path_graph(6),{1,4},{0}),
                  (nx.cycle_graph(6),{1,3},{2})]:
        for i,j in G.edges:
            G[i][j]['red'] = int(i%2==0 and j==i+1)
        if len(G)==4 and len(Y)==2:
            G[1][3]['red'] = 1
        check(G,Y,S)
    G = nx.complete_graph(6)
    for i,j in G.edges:
        G[i][j]['red'] = int(i==0 or i>=3)
    assert symbolic(G,{3},{0,1,2})==1
    S = {0,1,2}
    assert len(S-eligible(G,{3}))==2
    G,p = recolor(G,{3},S)
    assert S<=eligible(G,{3})
    w = realize(G,{3},S)
    assert len(basis(krylov(G,{3},w),S))==1
    print('recolored K6 rank one')


if __name__=='__main__':
    tests()
    gauge_checks()
