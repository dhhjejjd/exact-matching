"""Exact symbolic localization via circulation forms. See flowblade.md.
Assumes simple graphs, integer supply and site-vertex names, disjoint sites
and supplies, and a matching saturating the baseline markers.
Requires NetworkX, SymPy, bladecore.py and foldspan.py.
"""
from collections import defaultdict, deque
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from random import Random

import networkx as nx
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from bladecore import contacts, masks, perfect, sample, small_cluster, transform
from trihom import triangle_basis


def independent(matrix):
    return DomainMatrix.from_Matrix(matrix).rank() == matrix.cols


def augment(items, free):
    """Maximum selection independent under free and taking one per owner."""
    owners = [i for i,_ in items]
    J = set()
    while True:
        used = {owners[e]:e for e in J}
        left = set(range(len(items)))-J
        parent = {e:None for e in left if owners[e] not in used}
        queue = deque(parent)
        while queue:
            e = queue.popleft()
            if e in J:
                nxt = (f for f in left if owners[f] == owners[e])
            elif free(J | {e}):
                while e is not None:
                    J.symmetric_difference_update({e})
                    e = parent[e]
                break
            else:
                nxt = (f for f in J if f not in parent and free(J-{f} | {e}))
            for f in nxt:
                if f not in parent:
                    parent[f] = e
                    queue.append(f)
        else:
            return J


def choose(items):
    @lru_cache(None)
    def oracle(I):
        return independent(sp.Matrix.hstack(*(items[j][1] for j in sorted(I))))
    J = augment(items,lambda I: oracle(frozenset(I)))
    return {items[j][0] for j in J}


def labels(Q,sites,N,assignment=None):
    """Return generic column chart, matched supplies, and resolution rounds."""
    n = len(Q)
    m = len(sites)
    r = n-m
    A = [set().union(*P.values()) for P in N]
    G = nx.Graph()
    markers = [('m',i) for i in range(m)]
    G.add_nodes_from(markers)
    G.add_nodes_from(Q)
    G.add_edges_from((markers[i],q) for i in range(m) for q in A[i])

    def saturation(D):
        J = G.subgraph(set(G)-set(D))
        return nx.bipartite.maximum_matching(J,top_nodes=markers)
    if assignment is None:
        mates = saturation([])
        assignment = [mates[z] for z in markers]
    assert len(assignment)==len(set(assignment))==m
    assert all(v in A[i] for i,v in enumerate(assignment))
    roots = sorted(set(Q)-set(assignment))
    X = {q:sp.eye(r)[:,j] for j,q in enumerate(roots)}
    d = []
    for i in range(m):
        I,W = small_cluster(Q,sites,N,i)
        d.append(len(W)-len(I))
    todo = set(range(m))
    rounds = []
    while todo:
        layer = {}
        for i in sorted(todo):
            B = []
            for q in sorted(A[i] & X.keys()):
                if len(B)==d[i]:
                    break
                if len(saturation(B+[q]))==2*m:
                    B.append(q)
            if len(B)==d[i]:
                layer[i] = B
        if not layer:
            # Source SCCs depend only on previously resolved labels and
            # the labels within their own batch.
            arcs = nx.DiGraph()
            arcs.add_nodes_from(todo)
            inv = {assignment[i]:i for i in todo}
            arcs.add_edges_from((inv[q],i) for i in todo for q in A[i] if q in inv)
            pending = {}
            for C in nx.strongly_connected_components(arcs):
                if any(v not in C for i in C for v in arcs.pred[i]):
                    continue
                I = sorted(C)
                U = sp.eye(len(I))
                W = sp.zeros(len(I),r)
                for t,i in enumerate(I):
                    for a,j in enumerate(I):
                        if i!=j and assignment[j] in A[i]:
                            U[t,a] = sp.Symbol(f'u{i}_{j}')
                    B = []
                    for q in sorted(A[i] & X.keys()):
                        if len(saturation(B+[q]))==2*m:
                            B.append(q)
                            W[t,:] += sp.Symbol(f'w{i}_{q}')*X[q].T
                Y = U.adjugate()*W
                pending.update({i:Y[t,:].T for t,i in enumerate(I)})
            assert pending
            rounds.append(set(pending))
            todo.difference_update(pending)
            X.update({assignment[i]:v for i,v in pending.items()})
            continue
        rounds.append(set(layer))
        for i,B in layer.items():
            X[assignment[i]] = sum((sp.Symbol(f'x{i}_{j}')*X[q]
                                    for j,q in enumerate(B)),sp.zeros(r,1))
        todo.difference_update(layer)
    return X,assignment,rounds


def circulation_forms(G):
    """Generate rational coefficient matrices of the pinned inverse span.
    Each output is (port-to-block lookup, skew coefficient matrix).
    """
    for block in nx.biconnected_components(G):
        J = G.subgraph(block)
        V = sorted(block)
        k = len(V)
        assert k%2==1
        lookup = {}
        for v in V:
            todo = [v]
            while todo:
                w = todo.pop()
                if w in lookup:
                    continue
                lookup[w] = V.index(v)
                todo.extend(u for u in G[w] if u not in block)
        C = nx.cycle_basis(J)
        edge = defaultdict(list)
        for j,cycle in enumerate(C):
            for u,v in zip(cycle,cycle[1:]+cycle[:1]):
                edge[u,v].append((j,1))
                edge[v,u].append((j,-1))

        @lru_cache(None)
        def pf(U):
            # Sparse polynomial, keyed by exponent tuple in cycle coordinates.
            if not U:
                return {(0,)*len(C):1}
            out = defaultdict(int)
            deg = dict(J.subgraph(U).degree())
            v = min(U,key=deg.get)
            if deg[v] >= 2:
                v = max(U,key=deg.get)
            t = U.index(v)
            U = (v,)+U[:t]+U[t+1:]
            for h,w in enumerate(U[1:]):
                if not edge[v,w]:
                    continue
                for exp,c in pf(U[1:h+1]+U[h+2:]).items():
                    for j,a in edge[v,w]:
                        E = exp[:j]+(exp[j]+1,)+exp[j+1:]
                        out[E] += c*a*(-1)**(h+t)
            return {E:c for E,c in out.items() if c}

        coeff = defaultdict(lambda: sp.zeros(k))
        for a,b in combinations(range(1,k),2):
            U = tuple(v for j,v in enumerate(V) if j not in (0,a,b))
            for e,c in pf(U).items():
                coeff[e][a,b] = (-1)**(a+b)*c
                coeff[e][b,a] = -coeff[e][a,b]
        for M in coeff.values():
            yield lookup,M
        pf.cache_clear()


def wedge(x,y):
    return sp.Matrix([x[a]*y[b]-x[b]*y[a] for a,b in combinations(range(len(x)),2)])


def relations(P,X):
    """Fundamental dependencies among physical exit labels, clearing denominators."""
    exits = [(v,q) for v in sorted(P) for q in sorted(P[v])]
    basis = []
    for e in exits:
        M = sp.Matrix.hstack(*(X[q] for v,q in basis+[e]))
        if independent(M):
            basis.append(e)
    if not basis:
        return []
    A = sp.Matrix.hstack(*(X[q] for v,q in basis))
    rows = list(DomainMatrix.from_Matrix(A.T).rref()[1])
    ans = []
    for e in exits:
        if e in basis:
            continue
        L = basis+[e]
        M = A.row_join(X[e[1]])[rows,:]
        z = []
        for j,(v,q) in enumerate(L):
            B = M.copy()
            B.col_del(j)
            z.append((v,(-1)**j*B.det(method='domain-ge')*X[q]))
        ans.append(z)
    return ans


def generators(H,D,P,X):
    def basis(L):
        B = []
        for q in sorted(L):
            if independent(sp.Matrix.hstack(*B,X[q])):
                B.append(X[q])
        return B
    full = len(basis(set().union(*P.values())))
    if full<2:
        return
    for p in P:
        if len(basis(P[p])) == full:
            for v,w in combinations(set(P)-{p},2):
                if perfect(H.subgraph(set(D)-{v,w,p})):
                    for a,b in product(basis(P[v]),basis(P[w])):
                        u = wedge(a,b).applyfunc(sp.expand)
                        if any(u):
                            yield u
            return
    Z = relations(P,X)
    r = len(next(iter(X.values())))
    lookup,forms = triangle_basis(H.subgraph(D))
    for M in forms:
        for A,B in combinations_with_replacement(Z,2):
            u = sp.zeros(r*(r-1)//2,1)
            for v,x in A:
                for w,y in B:
                    c = M[lookup[v],lookup[w]]
                    if c:
                        u += c*wedge(x,y)
            u = u.applyfunc(sp.expand)
            if any(u):
                yield u


def localize(H,Q,sites,assignment=None,layers=False):
    """Return selected site indices. In layer mode None denotes a cyclic dependency."""
    if len(Q)-len(sites)<2:
        return set()
    N = contacts(H,Q,sites)
    data = labels(Q,sites,N,assignment)
    X,p,rounds = data
    if not layers:
        return choose([(i,u) for i,D in enumerate(sites)
                        for u in generators(H,D,N[i],X)])
    prior = set(Q)-set(p)
    keep = set()
    todo = set(range(len(sites)))
    while todo:
        I = {i for i in todo if set().union(*N[i].values())-{p[i]} <= prior}
        if not I:
            return None
        todo.difference_update(I)
        items = []
        for i in I:
            A = set().union(*N[i].values())
            for a,b in combinations(sorted(A-{p[i]}),2):
                J = H.subgraph(set(sites[i])|{p[i],a,b})
                if perfect(J):
                    items.append((i,wedge(X[a],X[b]).applyfunc(sp.expand)))
        keep.update(choose(items))
        prior.update(p[i] for i in I)
    return keep


def inverse_entries(G,T):
    """Span of the pinned inverse entries restricted to demanded vertices."""
    from pfspace import mask,span
    p = min(G)
    L = sorted(T-{p})
    pairs = list(combinations(L,2))
    if not pairs:
        return
    B = set(G)
    # Common factor Pf(G-p) suppressed. Put the pin first in vertex order.
    products = [(mask(B-{p,u,v}),)+tuple(mask(B-{z}) for z in L if z not in (u,v))
                for u,v in pairs]
    for row in span(G,products):
        M = defaultdict(int)
        for j,c in row.items():
            u,v = pairs[j]
            M[u,v],M[v,u] = c,-c
        yield M


def width_basis(H,Q,sites,assignment=None,cuts=False):
    """Use signed products. cuts=True uses SCC order, or pass a supply order."""
    from pfspace import mask,span
    N = contacts(H,Q,sites)
    m,r = len(sites),len(Q)-len(sites)
    if r<2 or not m:
        return set()
    A = [set().union(*P.values()) for P in N]
    markers = [('z',i) for i in range(m)]
    G = nx.Graph()
    G.add_nodes_from(markers+list(Q))
    G.add_edges_from((markers[i],q) for i in range(m) for q in A[i])

    @lru_cache(None)
    def saturated(U):
        return len(nx.bipartite.maximum_matching(G.subgraph(set(G)-U),
                                                 top_nodes=markers))==2*m
    if assignment is None:
        mates = nx.bipartite.maximum_matching(G,top_nodes=markers)
        assignment = [mates[z] for z in markers]
    roots = sorted(set(Q)-set(assignment))
    order = markers+list(assignment)+roots
    K = nx.relabel_nodes(G,{v:i for i,v in enumerate(order)})
    whole = mask(range(2*m))

    def sym(U):
        return sp.Symbol('p'+str(U))
    X = {q:sp.eye(r)[:,j]*sym(whole) for j,q in enumerate(roots)}
    for j,q in enumerate(assignment):
        X[q] = sp.Matrix([(-1)**(m-j)*sym((whole^(1<<(m+j)))|(1<<(2*m+h)))
                          for h in range(r)])

    def candidates(i):
        E = [(v,q) for v in sorted(N[i]) for q in sorted(N[i][v])]
        basis,U = [],set()
        for e in E:
            if e[1] not in U and saturated(frozenset(U|{e[1]})):
                U.add(e[1])
                basis.append(e)
        if len(basis)<2:
            return
        rows = []
        for j,q in enumerate(roots):
            if q not in U and saturated(frozenset(U|{q})):
                U.add(q)
            else:
                rows.append(j)
        assert len(basis)==len(rows)
        Z = []
        for e in E:
            if e in basis:
                continue
            L = basis+[e]
            M = sp.Matrix.hstack(*(X[q] for v,q in L))[rows,:]
            z = []
            for j,(v,q) in enumerate(L):
                B = M.copy()
                B.col_del(j)
                z.append((v,(-1)**j*B.det(method='domain-ge')*X[q]))
            Z.append(z)
        lookup,forms = triangle_basis(H.subgraph(sites[i]))
        for B,C in combinations_with_replacement(Z,2):
            for M in forms:
                col = sp.zeros(r*(r-1)//2,1)
                for v,x in B:
                    for w,y in C:
                        c = M[lookup[v],lookup[w]]
                        if c:
                            col += c*wedge(x,y)
                if any(col):
                    yield col

    items = [(i,c) for i in range(m) for c in candidates(i)]

    @lru_cache(None)
    def supported(s):
        U = int(str(s)[1:])
        return perfect(K.subgraph(v for v in K if U>>v&1))

    @lru_cache(None)
    def nonzero(f):
        f = sp.expand(f.xreplace({s:0 for s in f.free_symbols if not supported(s)}))
        names = sorted(f.free_symbols,key=str)
        if not names:
            return f!=0
        terms = sp.Poly(f,*names).terms()
        if len(terms)==1 or m==1:
            return True
        common = [min(E[j] for E,c in terms) for j in range(len(names))]
        products = [tuple(int(str(s)[1:]) for s,d,g in zip(names,E,common) for _ in range(d-g))
                    for E,c in terms]
        graph,tree = K,None
        if cuts is not False:
            from cuttensor import marker_query
            supply_order = None if cuts is True else [order.index(q) for q in cuts]
            graph,tree,_ = marker_query(K,m,products,supply_order)
        return any(sum(c*terms[j][1] for j,c in row.items())!=0
                   for row in span(graph,products,tree))

    @lru_cache(None)
    def oracle(I):
        if len(I)>r*(r-1)//2:
            return False
        M = sp.Matrix.hstack(*(items[j][1] for j in sorted(I)))
        return any(nonzero(M[list(rows),:].det(method='domain-ge'))
                   for rows in combinations(range(M.rows),len(I)))
    J = augment(items,lambda I:oracle(frozenset(I)))
    return {items[j][0] for j in J}


def check():
    rng = Random(4250)
    counts = defaultdict(int)

    def run(r, patterns, compare=True, cyclic=False):
        m = len(patterns)
        Q = list(range(r+m))
        p = list(range(r,r+m))
        H = nx.Graph()
        H.add_nodes_from(Q)
        S = []
        for j,(kind,lists) in enumerate(patterns):
            D = list(range(len(H),len(H)+len(lists)))
            S.append(set(D))
            if kind=='bow':
                nx.add_cycle(H,D[:3])
                nx.add_cycle(H,D[2:])
            elif kind=='clique':
                H.add_edges_from(combinations(D,2))
            elif len(D)>1:
                nx.add_cycle(H,D)
            H.add_edges_from((v,q) for v,N in zip(D,lists) for q in N)
            H.add_edge(D[0],p[j])
        J = localize(H,Q,S,p)
        if compare and (m==1 or (r==2 and m==2)):
            assert len(width_basis(H,Q,S,p))==len(J)
            counts['width comparisons'] += 1
        A = localize(H,Q,S,p,True)
        assert cyclic == (A is None)
        assert len(J) <= r*(r-1)//2
        # Direct randomized rational evaluation is independent of the chart.
        for _ in range(2):
            assert len(sample(H,Q,S,rng)) == len(J)
        for K in (J,A):
            if K is None:
                continue
            ops = [('whole',None) if i in K else ('marker',None) for i in range(m)]
            F = transform(H,Q,S,ops)
            if compare:
                assert masks(F,Q)==masks(H,Q)
                counts['mask families'] += 1
        counts['instances'] += 1
        return len(J)

    # A forced exchange in the partition/linear matroid intersection.
    a,b = sp.eye(2).columnspace()
    assert len(choose([(0,a),(0,b),(1,a)]))==2
    # Nonuniform, overlapping surplus-four sets. No full marker row.
    P = [('ring',[[],[0],[1],[2],[3]])]*4+[('ring',[[],[2],[3],[4],[5]])]*4
    counts['pentagon basis'] = run(6,P,False)
    for kind in ('ring','bow','clique'):
        run(3,[(kind,[[],[0],[1],[2],[0,1]]),
               ('ring',[[],[0],[3]]),('ring',[[],[1],[4]])])
    # Unresolved pair forcing a cyclic solve, followed by an acyclic row.
    run(4,[('ring',[[],[0],[5]]),('ring',[[],[1],[4]]),
           ('ring',[[],[2],[5]])],cyclic=True)
    # Cyclic neighbors redundant for resolving generic labels.
    run(3,[('ring',[[4],[0],[1],[2],[0]]),
           ('ring',[[3],[1],[2],[0],[2]])],cyclic=True)
    for _ in range(18):
        r = rng.choice((2,3))
        P = []
        for i in range(rng.randint(1,3)):
            P.append((rng.choice(('bow','clique','ring')),
                      [[q for q in range(r+i) if rng.random()<.26] for _ in range(5)]))
        run(r,P)
    print('Passed',dict(counts))


if __name__ == '__main__':
    check()

