"""Aggregate charged triangles in matching spectra (gatestar.md).
Edges are indexed (u,v,integer weight) on vertices 0,...,n-1.
Needs NetworkX and the accompanying foldspan.py and oddspan.py.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

import networkx as nx

from foldspan import assign, brute, spectrum
from oddspan import certificate, dense, graph, local_span, optimum, subset_leaf


def key(x,y):
    return frozenset((x,y))


def sites(n,E):
    """Extract three-vertex shores. Keep their own signs, ignore larger cuts."""
    V = frozenset(range(n))
    result = []
    omitted = 0
    for s in (1,-1):
        value = optimum(graph(n,E,s))
        if value is None or n==0:
            return ({},{}),0
        z = certificate(n,E,s,-s*value)
        a = Counter()
        for X,w in z.items():
            if n-len(X)==3 and len(X)!=3:
                X = V-X
            if len(X)==3:
                a[X] += w
            else:
                omitted += w
        result.append(a)
    return tuple(result),omitted


def prices(n,E,charges):
    """Doubled potentials for each adjusted assignment relaxation."""
    out = []
    for s,a in zip((1,-1),charges):
        table = Counter()
        for T,q in a.items():
            for x,y in combinations(T,2):
                table[key(x,y)] += q
        out.append(assign(n,[(x,y,s*w+table[key(x,y)]) for x,y,w in E],1))
    B = 2*sum(sum(a.values()) for a in charges)-sum(map(sum,out))
    return out,B


def tight_patterns(F):
    """Pair supports for one matched pair inside every triple of F.
    F is a connected graph on triples joined along shared pairs.
    """
    root = next(iter(F))
    out = []
    for x,y in combinations(sorted(root),2):
        pairs = {key(x,y)}
        occupied = {x,y}
        for parent,T in nx.bfs_edges(F,root):
            a,b = T & parent
            v, = T-parent
            if any(P<=T for P in pairs):
                continue
            free = {a,b}-occupied
            if len(free)!=1 or v in occupied:
                break
            u, = free
            pairs.add(key(u,v))
            occupied.update([u,v])
        else:
            out.append(frozenset(pairs))
    return out

def all_triangles(n,E):
    adj = [set() for _ in range(n)]
    for u,v,w in E:
        adj[u].add(v)
        adj[v].add(u)
    return [frozenset((x,y,z)) for x in range(n) for y in sorted(adj[x]) if y>x
            for z in sorted(adj[x]&adj[y]) if z>y]


def without_crossings(a):
    """Cancel pairs of positive charges sharing two vertices."""
    b = dict(a)
    for X,Y in combinations(list(a),2):
        if len(X&Y)==2:
            r = min(b[X],b[Y])
            b[X] -= r
            b[Y] -= r
    return [X for X,q in b.items() if q>0]


def lp(n,E,triangles,s,exact):
    """Return doubled primal and triangle dual entries, exact or proposed."""
    m = len(E)
    bypair = defaultdict(list)
    for i,(x,y,w) in enumerate(E):
        bypair[key(x,y)].append(i)
    C = [[i for x,y in combinations(T,2) for i in bypair[key(x,y)]] for T in triangles]
    if not exact:
        from scipy.optimize import linprog
        from scipy.sparse import lil_matrix
        D = lil_matrix((n,m))
        A = lil_matrix((len(C),m))
        for i,(x,y,w) in enumerate(E):
            D[x,i] = D[y,i] = 1
        for j,row in enumerate(C):
            A[j,row] = 1
        r = linprog([s*w for x,y,w in E],A_ub=A.tocsr() if C else None,
                    b_ub=[1]*len(C) if C else None,A_eq=D.tocsr(),b_eq=[1]*n,
                    method='highs-ds')
        if not r.success:
            raise ValueError('no floating point proposal')
        return [round(2*x) for x in r.x],[-2*x for x in r.ineqlin.marginals]

    # Exact simplex with Bland pivots. A perfect matching supplies a
    # feasible basis after appending slacks and independent edge columns.
    from sympy import Matrix, zeros, ones
    G = graph(n,E,s)
    first = [bypair[key(x,y)][0] for x,y in nx.max_weight_matching(G,maxcardinality=True)]
    assert len(first)*2==n
    A = zeros(n+len(C),m+len(C))
    for i,(x,y,w) in enumerate(E):
        A[x,i] = A[y,i] = 1
    for j,row in enumerate(C):
        A[n+j,m+j] = 1
        for i in row:
            A[n+j,i] = 1
    rows = list(A.T.rref()[1])
    A = A[rows,:]
    initial = first+list(range(m,m+len(C)))+sorted(set(range(m))-set(first))
    basis = [initial[j] for j in A[:,initial].rref()[1]]
    c = Matrix([[s*w for x,y,w in E]+[0]*len(C)])
    while True:
        inv = A[:,basis].inv()
        values = inv*ones(len(rows),1)
        assert min(values)>=0
        dual = c[:,basis]*inv
        rc = c-dual*A
        j = next((i for i,v in enumerate(rc) if v<0),None)
        if j is None:
            out = dict(zip(basis,values))
            d = dict(zip(rows,dual))
            return ([2*out.get(i,0) for i in range(m)],
                    [-2*d[n+t] for t in range(len(C))])
        step = inv*A[:,j]
        r = min((values[i]/v,basis[i],i) for i,v in enumerate(step) if v>0)[2]
        basis[r] = j


def triangle_certificate(n,E,triangles,s,exact=False):
    """Check optimality with integer arithmetic independent of the LP backend."""
    m,q = lp(n,E,triangles,s,exact)
    active = without_crossings(dict(zip(triangles,q)))
    if active:
        _,q = lp(n,E,active,s,exact)
    else:
        q = []
    z = {T:int(round(v)) for T,v in zip(active,q) if round(v)}
    if any(a<0 for a in z.values()) or any(r<0 or int(r)!=r for r in m):
        raise ValueError('invalid scaled LP solution')
    m = list(map(int,m))
    deg = Counter()
    mass = Counter()
    for r,(x,y,w) in zip(m,E):
        deg[x] += r
        deg[y] += r
        mass[key(x,y)] += r
    if any(deg[v]!=2 for v in range(n)) or any(
            sum(mass[key(x,y)] for x,y in combinations(T,2))>2 for T in triangles):
        raise ValueError('infeasible primal solution')
    plus = Counter()
    for T,a in z.items():
        for x,y in combinations(T,2):
            plus[key(x,y)] += a
    val = sum(assign(n,[(x,y,2*s*w+plus[key(x,y)]) for x,y,w in E],1))-2*sum(z.values())
    if val!=2*sum(r*s*w for r,(x,y,w) in zip(m,E)):
        raise ValueError('objective mismatch')
    return z,val


def triangle_spectrum(n,E,stats=None,exact=False):
    """All totals by triangle-relaxed span. Input has a loopless edge list."""
    if stats is None:
        stats = Counter()
    if n==0:
        return {0:()}
    if optimum(graph(n,E,1)) is None:
        return {}
    T = all_triangles(n,E)
    charges = []
    budget = 0
    for s in (1,-1):
        try:
            z,v = triangle_certificate(n,E,T,s,exact)
        except (ImportError,ValueError,OverflowError,ArithmeticError):
            if exact:
                raise
            stats['fallback'] += 1
            z,v = triangle_certificate(n,E,T,s,True)
        charges.append(z)
        budget -= v
    stats['max budget'] = max(stats['max budget'],budget)
    doubled = [(x,y,2*w) for x,y,w in E]
    assert prices(n,doubled,charges)[1]==budget
    out = solve(n,doubled,charges,stats)
    assert all(q%2==0 for q in out)
    return {q//2:M for q,M in out.items()}



def cover_data(F):
    """A bounded degree graph on the triples, plus a rare pair per triple."""
    links = defaultdict(list)
    for T in sorted(F,key=sorted):
        for x,y in combinations(sorted(T),2):
            links[key(x,y)].append(T)
    H = nx.Graph()
    H.add_nodes_from(F)
    for line in links.values():
        H.add_edges_from(zip(line,line[1:]))
    avoid = {}
    for T in H:
        Q = [T]
        for v in nx.bfs_tree(H,T):
            if v!=T:
                Q.append(v)
            if len(set().union(*Q))>=5:
                break
        assert len(Q)<=5 and len(set().union(*Q))>=5
        used = set().union(*tight_patterns(H.subgraph(Q)))
        avoid[T] = next(key(x,y) for x,y in combinations(sorted(T),2)
                        if key(x,y) not in used)
    return avoid


def groups(n,E,charges,pot):
    """Partition the triples by shared pairs. Edges may have parallel copies."""
    active = set().union(*charges)
    if len(charges)!=2 or any(len(X)!=3 or not X<=set(range(n)) or
            type(q)!=int or q<=0 for a in charges for X,q in a.items()):
        raise ValueError('expected two dictionaries of positive integer triangle charges')
    H = nx.Graph()
    H.add_nodes_from(active)
    H.add_edges_from((X,Y) for X,Y in combinations(active,2) if len(X&Y)==2)
    plans = []
    switches = []
    remaining = set(range(len(E)))
    for family in sorted(nx.connected_components(H),key=lambda f:sorted(map(sorted,f))):
        V = sorted(set().union(*family))
        spine = sorted(set.intersection(*(set(X) for X in family)))
        blocks = defaultdict(list)
        for i,(x,y,w) in enumerate(E):
            if any(key(x,y)<=X for X in family):
                blocks[key(x,y)].append(i)
                remaining.remove(i)

        def good(I):
            names = {v for i in I for v in E[i][:2]}
            cost = sum(E[i][2] for i in I)
            return all(2*s*cost-sum(p[v] for v in names)
                       +2*sum(a.get(X,0) for X in family)==0
                       for s,p,a in zip((1,-1),pot,charges))

        start = len(switches)
        if len(family)==1:
            pivot = next((i for L in blocks.values() for i in L if good((i,))),None)
            if pivot is None:
                if blocks:
                    switches.append(2)
            elif any(E[i][2]!=E[pivot][2] for i in blocks[key(*E[pivot][:2])]):
                switches.append(2)
            data = pivot
        elif len(family)==2:
            a,b = spine
            x,y = sorted(set(V)-set(spine))
            full = [I for u,v in ((x,y),(y,x))
                    for I in product(blocks.get(key(a,u),()),blocks.get(key(b,v),()))]
            F = next((I for I in full if good(I)),None)
            data = (full,F)
            switches.append(5)
        elif len(V)==4:
            a,b,c,d = V
            pairings = [(key(a,x),frozenset(V)-{a,x}) for x in (b,c,d)]
            first = next((P for P in pairings if any(good(I) for I in
                          product(*(blocks.get(X,()) for X in P)))),pairings[0])
            data = (first,pairings)
            switches.append(3)
        else:
            F = H.subgraph(family)
            data = F,cover_data(F)
            switches.extend([2]*len(F))
        plans.append((V,spine,blocks,data,start,len(switches)))
    return plans,switches,sorted(remaining)


def edge_excess(E,charges,pot):
    W = Counter()
    for T,q in charges[0].items():
        for x,y in combinations(T,2):
            W[key(x,y)] += q
    return [2*(w+W[key(x,y)])-pot[0][x]-pot[0][y] for x,y,w in E]


def rows_for_component(C,L,slack,B):
    """Keep one lift per support and attainable lower slack up to budget."""
    rows = []
    for pattern in tight_patterns(C):
        table = {0:()}
        for X in pattern:
            table = {q+slack[i]:M+(i,) for q,M in table.items() for i in L.get(X,())
                     if q+slack[i]<=B}
        T = frozenset().union(*pattern)
        rows.extend((T,M) for M in table.values())
    return rows


def colorings(switches,r):
    """All prescriptions on at most r switch names, by bit projections."""
    n = len(switches)
    if n<=r:
        yield from product(*(range(d) for d in switches))
        return
    if not r:
        yield (0,)*n
        return
    width = (n-1).bit_length()
    for bits in combinations(range(width),min(width,r-1)):
        mask = sum(1<<i for i in bits)
        sizes = {}
        for i,d in enumerate(switches):
            sizes[i&mask] = max(sizes.get(i&mask,0),d)
        for values in product(*(range(d) for d in sizes.values())):
            f = dict(zip(sizes,values))
            yield tuple(f[i&mask]%d for i,d in enumerate(switches))


def build(n,E,plans,remaining,settings,stats,slack,B):
    """Build the graph and a lift record for each selected local mode."""
    order = n
    edges,lifts,cancel = [],[],[]
    def fresh():
        nonlocal order
        order += 1
        return order-1

    def add(x,y,I=(),cost=None):
        j = len(edges)
        edges.append((x,y,sum(E[i][2] for i in I) if cost is None else cost))
        lifts.append(tuple(I))
        return j

    def keep(i):
        return add(*E[i][:2],(i,))

    def selector(V,rows):
        # All represented masks are one toggle away from a common mask.
        if not rows:
            return False
        R = next(rows[0][0]^set([v]) for v in V
                 if all(len((rows[0][0]^set([v]))^T)==1 for T,I in rows))
        z = fresh()
        arms = {}
        for v in V:
            arms[v] = v
            if v in R:
                arms[v] = fresh()
                add(v,arms[v])
        for T,I in rows:
            v, = T^R
            add(z,arms[v],I)
        return True

    for i in remaining:
        keep(i)
    for V,spine,L,data,start,stop in plans:
        mode = settings[start] if start<stop else 0
        if len(V)==3:
            pivot = data
            if not mode and pivot is None:
                continue
            z = fresh()
            arms = {v:fresh() for v in V}
            for v in V:
                add(v,arms[v])
            marked = set()
            for X,indices in L.items():
                v, = set(V)-X
                for i in indices:
                    special = not mode and X==key(*E[pivot][:2])
                    if special and E[i][2]!=E[pivot][2]:
                        continue
                    j = add(z,arms[v],(i,))
                    if special:
                        marked.add(j)
            if not mode:
                a,b,w = E[pivot]
                j = add(arms[a],arms[b],cost=-w)
                cancel.append((j,marked))
                stats['bypass gadgets'] += 1
            else:
                stats['mandatory selectors'] += 1
        elif len(V)==4 and len(spine)==2:
            a,b = spine
            x,y = sorted(set(V)-set(spine))
            full,F = data
            if not mode:
                # Keep the spine and the sides of one full realization.
                pairs = [key(a,b)]
                if F:
                    pairs.extend(key(*E[i][:2]) for i in F)
                for X in pairs:
                    for i in L.get(X,()):
                        keep(i)
                stats['diamond paths'] += 1
            else:
                chosen = (key(a,x),key(a,y),key(b,x),key(b,y))[mode-1]
                rows = [(X,(i,)) for X in (key(a,b),chosen) for i in L.get(X,())]
                rows.extend((frozenset(V),I) for I in full)
                if not selector(V,rows):
                    return None
                stats['diamond selectors'] += 1
        elif len(V)==4:
            first,pairings = data
            for X in set(first+pairings[mode]):
                for i in L.get(X,()):
                    keep(i)
            stats['four vertex unions'] += 1
        else:
            F,avoid = data
            marked = {T for T,b in zip(avoid,settings[start:stop]) if b}
            banned = {avoid[T] for T in F if T not in marked}
            live = {X:J for X,J in L.items() if X not in banned}
            for C in nx.connected_components(F.subgraph(marked)):
                D = F.subgraph(C)
                rows = rows_for_component(D,live,slack,B)
                if not selector(sorted(set().union(*C)),rows):
                    return None
                for X in list(live):
                    if any(X<=T for T in C):
                        del live[X]
                stats['large selectors'] += 1
            for J in live.values():
                for i in J:
                    keep(i)
            stats['large branches'] += 1
    def lift(M):
        chosen = set(M)
        for j,marked in cancel:
            if j in chosen:
                assert len(chosen&marked)==1
                chosen -= marked
        return tuple(sorted(i for j in chosen for i in lifts[j]))
    return order,edges,lift


def solve(n,E,charges=None,stats=None):
    """Use supplied charges, or attempt to obtain them from weighted matching."""
    if stats is None:
        stats = Counter()
    if not n:
        return {0:()}
    if optimum(graph(n,E,1)) is None:
        return {}
    if charges is None:
        charges,omitted = sites(n,E)
        stats['omitted mass'] += omitted
    pot,B = prices(n,E,charges)
    assert B>=0
    plans,switches,remaining = groups(n,E,charges,pot)
    out = {}
    slack = edge_excess(E,charges,pot)
    assert all(q>=0 for q in slack)
    for settings in colorings(switches,1000*B):
        instance = build(n,E,plans,remaining,settings,stats,slack,B)
        if instance is None:
            continue
        order,edges,lift = instance
        if optimum(graph(order,edges,1)) is None:
            continue
        assert local_span(order,edges)<=B
        stats['feasible branches'] += 1
        leaf = subset_leaf if order<=min(16,B) else spectrum
        for q,M in leaf(order,edges).items():
            P = lift(M)
            assert sorted(v for i in P for v in E[i][:2])==list(range(n))
            assert sum(E[i][2] for i in P)==q
            out[q] = P
    return out

def test():
    rng = Random(1821)
    stats = Counter()

    def check(n,E,custom=None,exact=False):
        sol = (triangle_spectrum(n,E,stats,exact) if custom is None else
               solve(n,E,custom,stats))
        assert set(sol)==brute(n,E),(n,E,custom,sol)
        for q,M in sol.items():
            assert sorted(v for j in M for v in E[j][:2])==list(range(n))
            assert sum(E[j][2] for j in M)==q
        stats['LP cases' if custom is None else 'custom cases'] += 1

    for G in nx.graph_atlas_g():
        n = len(G)
        if n<=6 and n%2==0:
            check(n,[(x,y,(x+2*y)%3-1) for x,y in G.edges],exact=n<=4)
    for _ in range(44):
        n = rng.choice((4,6,8))
        E = [(i,i+1,0) for i in range(0,n,2)]
        E.extend((x,y,rng.choice((-1,0,1))) for x,y in combinations(range(n),2)
                 if rng.random()<0.35)
        check(n,E)
    # Exact arithmetic with input costs too large for accurate float recovery.
    check(6,[(x,y,10**40*(x+y)+(x*y)%2) for x,y in combinations(range(6),2)],exact=True)
    # Force local shapes independently of the LP solver's choice of support.
    for sets in (((0,1,2),), ((0,1,2),(0,1,3)), ((0,1,2),(0,1,3),(0,2,3)),
                 ((0,1,2),(1,2,3),(2,3,4)),
                 ((0,1,2),(0,1,3),(0,2,3),(1,2,3),(2,3,4))):
        E = [(x,y,0) for x,y in combinations(range(6),2)]
        E.append((0,1,1))
        for s in (0,1):
            a = ({},{})
            for i,T in enumerate(sets):
                a[(i+s)%2][frozenset(T)] = 1
            check(6,E,a)
    # Triangle with no good edge. Both empty and mandatory modes are needed.
    check(6,[(x,y,0) for x,y in combinations(range(6),2)],
          ({frozenset((0,1,2)):1},{frozenset((0,1,2)):1}))
    # Test the projected color family independently of gadget feasibility.
    radices = [2,5,3,2,5,2,3,2]
    settings = list(colorings(radices,2))
    for i,j in combinations(range(len(radices)),2):
        assert len({(p[i],p[j]) for p in settings})==radices[i]*radices[j]
    for m,k in ((9,3),(15,3),(24,4)):
        n,E = dense(m,k)
        s = Counter()
        out = triangle_spectrum(n,E,s)
        assert set(out)==set(range((m+k)//2,(m+k)//2+k+1))
        assert s['max budget']==4*k and s['feasible branches']==1
        stats['forced stars'] += 1
    assert all(stats[t] for t in ('large selectors','four vertex unions','diamond paths',
                                 'diamond selectors','mandatory selectors','bypass gadgets'))
    print(dict(stats))


if __name__=='__main__':
    test()


