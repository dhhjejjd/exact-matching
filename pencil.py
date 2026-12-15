"""Full-row coefficient ranks and restricted projections for pencil.md.
Python 3.10+, NetworkX, SciPy, SymPy. Certified cutting planes plus
a small path reference. See the note for the polynomial algorithm.
"""
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx


def pm(G):
    return len(G)==2*len(nx.max_weight_matching(G,maxcardinality=True))


def extrema(G):
    def opt(sign):
        H = G.copy()
        for u,v,d in H.edges(data=True):
            d['cost'] = sign*d['red']
        M = nx.max_weight_matching(H,maxcardinality=True,weight='cost')
        assert len(M)*2==len(H)
        return sum(H[u][v]['red'] for u,v in M)
    return opt(-1),opt(1)


def charge(G,u,v,color,discount):
    return int(G[u][v]['red']==color)-int(v in discount)


def endpoint(G,Y,color,discount=frozenset()):
    """Minimum color count on an even factor with all tails outside Y used."""
    inf = float('inf')
    @lru_cache(None)
    def visit(R,sinks,tip):
        best = inf
        if tip is None:
            if not sinks:
                if not R:
                    return 0
                u = min(R)
                for v in R.intersection(G[u]):
                    pair = charge(G,u,v,color,discount)+charge(G,v,u,color,discount)
                    best = min(best,pair+visit(R-{u,v},sinks,None))
                return best
            tip = min(sinks)
            sinks = sinks-{tip}
        # Stop (unused sink or the current path source), or extend backwards.
        best = visit(R,sinks,None)
        for u in R.intersection(G[tip]):
            best = min(best,charge(G,u,tip,color,discount)+visit(R-{u},sinks,u))
        return best
    return visit(frozenset(G)-Y,frozenset(Y),None)


def certified_endpoint(G,Y,color,discount=frozenset()):
    V = set(G)
    arcs = [(i,j) for i in V-Y for j in G[i]]
    bonus = len(G)+1
    profit = [bonus-charge(G,u,v,color,discount) for u,v in arcs]
    return bonus*len(V-Y)-certified_factor(G,arcs,profit)


def certified_factor(G,arcs,profit):
    """Cut generation for Kiraly-Makai's LP. Only return certified values.
    Requires odd-cycle-symmetric arc weights. Runtime of this practical
    solver is not the theoretical time bound.
    """
    from fractions import Fraction
    from math import lcm
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix

    V = set(G)
    if not arcs:
        return 0
    rows = [[j for j,e in enumerate(arcs) if e[k]==v] for v in G for k in [0,1]]
    bounds = [1]*len(rows)
    while True:
        A = csr_matrix(([1 for row in rows for _ in row],
                        ([i for i,row in enumerate(rows) for _ in row],
                         [j for row in rows for j in row])),shape=(len(rows),len(arcs)))
        sol = linprog([-v for v in profit],A_ub=A,b_ub=bounds,method='highs-ds')
        if not sol.success:
            raise ArithmeticError('LP solver failed')
        def rat(x):
            return Fraction(float(x)).limit_denominator(10**6)
        x = list(map(rat,sol.x))
        dual = [rat(-v) for v in sol.ineqlin.marginals]
        if min(x+dual)<0:
            raise ArithmeticError('negative entry')
        cover = [0]*len(arcs)
        for row,b,y in zip(rows,bounds,dual):
            if sum(x[j] for j in row)>b:
                raise ArithmeticError('primal row violation')
            for j in row:
                cover[j] += y
        if any(a<b for a,b in zip(cover,profit)):
            raise ArithmeticError('dual row violation')
        value = sum(a*b for a,b in zip(x,profit))
        if value!=sum(b*y for b,y in zip(bounds,dual)):
            raise ArithmeticError('duality gap')
        # Scaled undirected capacities; add a slack vertex of arbitrary degree.
        scale = lcm(*(a.denominator for a in x))
        H = nx.Graph()
        root = object()
        slack = dict.fromkeys(V,2*scale)
        for (u,v),a in zip(arcs,x):
            c = int(scale*a)
            slack[u] -= c
            slack[v] -= c
            H.add_edge(u,v,capacity=c+H.get_edge_data(u,v,{}).get('capacity',0))
        for v,b in slack.items():
            H.add_edge(root,v,capacity=b)
        T = nx.gomory_hu_tree(H)
        added = 0
        for u,v in list(T.edges):
            T.remove_edge(u,v)
            S = V-set(nx.node_connected_component(T,root))
            T.add_edge(u,v)
            if len(S)%2:
                row = [j for j,(a,b) in enumerate(arcs) if a in S and b in S]
                if sum(x[j] for j in row)>len(S)-1:
                    rows.append(row)
                    bounds.append(len(S)-1)
                    added += 1
        if not added:
            if value.denominator!=1:
                raise ArithmeticError('unexpected fractional optimum')
            return int(value)


def fast_endpoint(G,Y,color,discount=frozenset()):
    try:
        return certified_endpoint(G,Y,color,discount)
    except ArithmeticError:
        return endpoint(G,Y,color,discount)


def eligible(G,Y):
    return {x for x in G if len({G[x][v]['red'] for v in G[x] if v not in Y})<=1}


def rank(G,Y,backend=fast_endpoint,omit=frozenset()):
    V,Y = frozenset(G),frozenset(Y)
    omit = frozenset(omit)
    if not omit<=eligible(G,Y):
        raise ValueError('mixed omitted column outside the promise')
    @lru_cache(None)
    def factors(S):
        if not pm(G.subgraph(S)):
            return None
        H = nx.Graph()
        H.add_nodes_from(S)
        for u,v in G.subgraph(S).edges:
            if pm(G.subgraph(S-{u,v})):
                H.add_edge(u,v)
        return set(map(frozenset,nx.connected_components(H)))
    full = factors(V)
    if full is None:
        raise ValueError('perfect matching required')
    seen = dict.fromkeys(full,0)
    for y in Y:
        for x in V-{y}:
            after = factors(V-{x,y})
            if after is not None:
                for C in full-after:
                    seen[C] = max(seen[C],1+int(x in Y))
    loss = 0
    for C in full:
        a,b = extrema(G.subgraph(C))
        loss += (2-seen[C])*(b-a)
    d0,d1 = (backend(G,Y,c,{x for x in omit if any(
        G[x][v]['red']==c for v in G[x] if v not in Y)}) for c in (0,1))
    return len(G)-len(omit)-d0-d1-loss


def thin(G,Y):
    h = rank(G,Y)
    deleted = set()
    for x in eligible(G,Y):
        if rank(G,Y,omit=deleted|{x})==h:
            deleted.add(x)
    return set(G)-deleted,h


def certified_basis(G,Y,omit=frozenset(),rng=None):
    """Las Vegas; requires labels 0..N-1 for coeffrows.sampled."""
    from coeffrows import sampled
    h = rank(G,Y,omit=omit)
    if h==0:
        return set()
    while True:
        names = sampled(G,set(G)-set(omit),Y,rng)
        if names is not None and len(names)==h:
            return names


def symbolic(G,Y,omit=frozenset()):
    # Independent signed matching recursion over the polynomial ring.
    from sympy import Matrix,symbols,expand
    from sympy.polys.matrices import DomainMatrix
    V = sorted(G)
    t = symbols('t')
    edges = [tuple(sorted(e)) for e in G.edges]
    z = dict(zip(edges,symbols('x:'+str(len(edges)))))
    @lru_cache(None)
    def pf(S):
        if not S:
            return 1
        a = S[0]
        return sum((-1)**(i-1)*z[a,b]*t**G[a][b]['red']*
                   pf(S[1:i]+S[i+1:]) for i,b in enumerate(S) if i and (a,b) in z)
    def entry(x,y):
        if x==y:
            return expand(0)
        return expand((1 if x<y else -1)*(-1)**(x+y)*
                      pf(tuple(sorted(set(G)-{x,y}))))
    if not Y:
        return 0
    mat = Matrix([[entry(x,y).coeff(t,k) for y in Y for k in range(len(V)//2)]
                  for x in V if x not in omit])
    return DomainMatrix.from_Matrix(mat).rank()


if __name__=='__main__':
    r = Random(356)
    total = 0
    for i in range(120):
        n = 4+2*(i%2)
        G = nx.empty_graph(n)
        G.add_edges_from((u,u+1) for u in range(0,n,2))
        G.add_edges_from(e for e in combinations(G,2) if r.random()<.48)
        for u,v in G.edges:
            G[u][v]['red'] = r.randrange(2)
        Y = set(r.sample(range(n),i%(n+1)))
        for color in (0,1):
            assert certified_endpoint(G,Y,color)==endpoint(G,Y,color)
        a,b = rank(G,Y,endpoint),symbolic(G,Y)
        assert a==b,(i,Y,a,b)
        if i<40:
            omit = {x for x in eligible(G,Y) if (x+i)%3!=0}
            assert rank(G,Y,omit=omit)==symbolic(G,Y,omit)
            for c in (0,1):
                discount = {x for x in omit if any(
                    G[x][v]['red']==c for v in G[x] if v not in Y)}
                assert certified_endpoint(G,Y,c,discount)==endpoint(G,Y,c,discount)
        total += 1
    print('symbolic comparisons',total,flush=True)
    for n in range(2,6):
        G = nx.cycle_graph(2*n)
        for u,v in G.edges:
            G[u][v]['red'] = int(min(u,v)%2==0 and abs(u-v)==1)
        for Y,h in [(set(),0),({0},n),({0,2},n),({0,1},2*n)]:
            assert rank(G,Y)==h==symbolic(G,Y)
    print('pole multiplicities passed')
    rng = Random(421)
    for i in range(12):
        G = nx.cycle_graph(8)
        for u,v in G.edges:
            G[u][v]['red'] = rng.randrange(2)
        Y = {i%8,(i+3)%8}
        U,h = thin(G,Y)
        assert symbolic(G,Y,set(G)-U)==h
        W = certified_basis(G,Y,rng=rng)
        assert len(W)==h==symbolic(G,Y,set(G)-W)
    print('row thinning and certified bases passed')

