"""Deterministic signed-level matching and gammoid boxes. See foldspan.md.
Python 3.10+, NetworkX. Vertices in the matching interface are 0,...,n-1.
Input edges are indexed triples (u,v,integer cost), including parallel copies.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from random import Random

import networkx as nx


def signatures(D, sources, k):
    """Canonical whole separators of size < k for each singleton."""
    S = set(sources)
    net = nx.DiGraph()
    a,b = object(),object()
    big = len(D)+1
    net.add_nodes_from([a,b])
    for v in D:
        net.add_edge((v,0),(v,1),capacity=1)
        if v in S:
            net.add_edge(a,(v,0),capacity=big)
    for u,v in D.edges:
        net.add_edge((u,1),(v,0),capacity=big)

    @lru_cache(None)
    def cut(Q):
        for v in Q:
            net.add_edge((v,1),b,capacity=big)
        R = nx.algorithms.flow.preflow_push(net,a,b)
        for v in Q:
            net.remove_edge((v,1),b)
        todo = [a]
        seen = {a}
        for x in todo:
            for y,attr in R[x].items():
                if y not in seen and attr['flow'] < attr['capacity']:
                    todo.append(y)
                    seen.add(y)
        C = frozenset(v for v in D if (v,0) in seen and (v,1) not in seen)
        assert len(C) == R.graph['flow_value']
        return C

    @lru_cache(None)
    def grow(C):
        if len(C) >= k:
            return frozenset()
        out = {C}
        for x in C-S:
            B = cut(C.union(D.predecessors(x)))
            assert len(B)>len(C)
            out.update(grow(B))
        return frozenset(out)
    return {v:grow(cut(frozenset([v]))) for v in D}


def good(profiles):
    """Try all subsets of coordinates and one recorded cut per member."""
    for s in range(1,len(profiles)+1):
        for sub in combinations(profiles,s):
            if any(len(frozenset().union(*P)) < s for P in product(*sub)):
                return False
    return True


def boxes(D,S,domains,stats):
    """Yield sound Cartesian products covering all linkable tuples."""
    k = len(domains)
    if not k:
        yield ()
        return
    sig = signatures(D,S,k)
    names = {x for L in domains for v in L for C in sig[v] for x in C}
    ids = {x:i for i,x in enumerate(sorted(names))}
    width = max(0,len(ids)-1).bit_length()
    bound = sum(max((sum(map(len,sig[v])) for v in L),default=0) for L in domains)
    bits = min(width,max(0,bound-1))
    for I in combinations(range(width),bits):
        stats['hashes'] += 1
        stats['partial hashes'] += bits < width
        mask = sum(1<<j for j in I)
        groups = []
        for L in domains:
            g = defaultdict(set)
            for v in L:
                p = frozenset(frozenset(ids[x]&mask for x in C) for C in sig[v])
                g[p].add(v)
            groups.append(g)
        for P in product(*groups):
            if good(P):
                stats['boxes'] += 1
                yield tuple(g[p] for g,p in zip(groups,P))


def matching(G):
    return nx.max_weight_matching(G,maxcardinality=True)


def assign(n,edges,sign):
    """Return doubled vertex duals for minimization of sign times cost."""
    G = nx.Graph()
    G.add_nodes_from(range(2*n))
    for u,v,w in edges:
        for i,j in ((u,v),(v,u)):
            z = -sign*w
            if not G.has_edge(i,n+j) or G[i][n+j]['weight']<z:
                G.add_edge(i,n+j,weight=z)
    M = matching(G)
    if len(M)!=n:
        raise ValueError('no fractional perfect matching')
    mate = {max(i,j):min(i,j) for i,j in M}
    x = [0]*n
    changed = False
    for _ in range(n):
        changed = False
        for i,j in G.edges:
            i,j = min(i,j),max(i,j)
            p = mate[j]
            z = x[p]-G[i][j]['weight']+G[p][j]['weight']
            if x[i]>z:
                x[i] = z
                changed = True
        if not changed:
            break
    assert not changed
    y = [-G[mate[j]][j]['weight']-x[mate[j]] for j in range(n,2*n)]
    return [a+b for a,b in zip(x,y)]


def certificate(n,edges):
    a = assign(n,edges,1)
    z = assign(n,edges,-1)
    b = [-x-y for x,y in zip(a,z)]
    c = [2*w-a[u]-a[v] for u,v,w in edges]
    assert all(0<=c[i]<=b[u]+b[v] for i,(u,v,w) in enumerate(edges))
    return b,c,sum(a)


def reduced(b,edges,stats=None):
    """Return reduced totals and matching edge indices. A supplied certificate."""
    if stats is None:
        stats = Counter()
    n = len(b)
    budget = sum(b)
    if budget < 0:
        return {}
    base = defaultdict(nx.Graph)
    ids = {}
    for x,h in enumerate(b):
        base[abs(h)].add_node(x)
    base[0]
    types = defaultdict(list)
    for i,(u,v,c) in enumerate(edges):
        if u==v or not 0<=c<=b[u]+b[v]:
            raise ValueError('invalid edge or reduced cost')
        if b[u]+b[v]==0:
            base[abs(b[u])].add_edge(u,v)
            ids[u,v] = ids[v,u] = i
        elif b[u]+b[v]<=budget:
            if b[u]<b[v]:
                u,v = v,u
            types[b[u],b[v],c].append((u,v,i))
    levels = sorted(base,reverse=True)
    imbalance = Counter()
    for h in b:
        imbalance[abs(h)] += (h>0)-(h<0)

    demand = 0
    active = set()
    for h,g in zip(levels,levels[1:]):
        demand += imbalance[h]
        if demand < 0:
            return {}
        if demand:
            # A later negative interval could otherwise hide a huge positive one.
            if len(active)+h-g>budget:
                return {}
            active.update(range(g+1,h+1))
    assert len(active)<=budget
    types = {T:L for T,L in types.items() if T[0] in active and
             (T[1]==0 or (T[1] if T[1]>0 else 1-T[1]) in active)}

    def realize(pattern):
        # Check the positive minus negative balance at each nonzero layer.
        tally = Counter()
        for h,g,c in pattern:
            tally[h] += 1
            tally[abs(g)] += (g>0)-(g<0)
        if tally!=imbalance:
            return None
        layers = []
        for h in levels:
            incoming = [i for i,(a,g,c) in enumerate(pattern) if a>h and abs(g)==h]
            pos = [(i,j) for i,T in enumerate(pattern) for j in (0,1)
                   if T[0]==h and T[j]==h]
            if incoming or pos:
                layers.append((h,incoming,pos))
            elif 2*len(matching(base[h]))!=len(base[h]):
                return None

        def visit(at,lists):
            if at==len(layers):
                return {}
            h,incoming,pos = layers[at]
            G = base[h].copy()
            P = {x for x in G if b[x]>0}
            for i in incoming:
                dummy = n+i
                G.add_node(dummy)
                G.add_edges_from((dummy,v) for u,v,e in lists[i])
                if pattern[i][1]<0:
                    P.add(dummy)
            M = matching(G)
            if len(G)-2*len(M)!=len(pos):
                return None
            if not pos:
                ans = visit(at+1,lists)
                if ans is not None:
                    partner = {x:y for e in M for x,y in (e,tuple(reversed(e)))}
                    for i in incoming:
                        ans[i] = next(e for u,v,e in lists[i] if v==partner[n+i])
                return ans
            mate = {y:x for e in M for x,y in (e,tuple(reversed(e))) if x in P}
            assert len(mate)==len(G)-len(P)
            D = nx.DiGraph()
            D.add_nodes_from(sorted(P))
            for y,x in mate.items():
                D.add_edges_from((v,x) for v in G[y] if v!=x)
            S = P-set(mate.values())
            dom = [{e[j] for e in lists[i]} for i,j in pos]
            for box in boxes(D,S,dom,stats):
                sub = lists.copy()
                for (i,j),A in zip(pos,box):
                    sub[i] = [e for e in sub[i] if e[j] in A]
                if any(not A for A in sub):
                    continue
                ans = visit(at+1,sub)
                if ans is None:
                    continue
                for i,j in pos:
                    if i not in ans:
                        assert pattern[i][1]==h
                        ans[i] = sub[i][0][2]
                X = {next(e[j] for e in sub[i] if e[2]==ans[i]) for i,j in pos}
                R = G.subgraph(set(G)-X)
                lift = matching(R)
                assert len(X)==len(pos) and 2*len(lift)==len(R)
                partner = {x:y for e in lift for x,y in (e,tuple(reversed(e)))}
                for i in incoming:
                    ans[i] = next(e for u,v,e in lists[i] if v==partner[n+i])
                return ans
            return None

        choice = visit(0,[types[T] for T in pattern])
        if choice is None:
            return None
        marks = list(choice.values())
        used = {v for i in marks for v in edges[i][:2]}
        for G in base.values():
            marks.extend(ids[e] for e in matching(G.subgraph(set(G)-used)))
        assert sorted(v for i in marks for v in edges[i][:2])==list(range(n))
        return tuple(marks)

    out = {}
    for q in range(min(n//2,budget)+1):
        for pattern in combinations_with_replacement(sorted(types),q):
            if sum(h+g for h,g,c in pattern)!=budget:
                continue
            val = sum(c for h,g,c in pattern)
            if val in out:
                continue
            ans = realize(pattern)
            if ans is not None:
                out[val] = ans
                stats['strict to negative'] += any(g<0 for h,g,c in pattern)
                stats['positive pairs'] += any(g>0 for h,g,c in pattern)
    return out


def spectrum(n,edges,stats=None):
    G = nx.empty_graph(n)
    G.add_edges_from((u,v) for u,v,w in edges)
    if 2*len(matching(G))!=n:
        return {}
    b,c,a = certificate(n,edges)
    out = reduced(b,[(u,v,c[i]) for i,(u,v,w) in enumerate(edges)],stats)
    assert all((q+a)%2==0 for q in out)
    return {(q+a)//2:M for q,M in out.items()}

def split_shore(G,stats):
    """A tight shore of a nonbipartite matching covered graph, or None."""
    if nx.is_bipartite(G):
        return None
    V = set(G)
    sep = None
    for x,y in combinations(G,2):
        J = G.subgraph(V-{x,y})
        m = len(matching(J))
        if 2*m==len(J):
            if not nx.is_connected(J):
                sep = set(next(iter(nx.connected_components(J)))) | {x}
            continue
        D = {z for z in J if len(matching(J.subgraph(set(J)-{z})))==m}
        A = {w for v in D for w in J[v]}-D
        stats['barriers'] += 1
        return next(set(C) for C in nx.connected_components(G.subgraph(set(J)-A))
                    if len(C)>1 and len(C)%2==1)
    if sep:
        stats['2-cuts'] += 1
    return sep


def solid(n,edges,stats=None):
    """Integer span algorithm under the solid support promise."""
    if stats is None:
        stats = Counter()
    G = nx.empty_graph(n)
    G.add_edges_from((u,v) for u,v,w in edges)
    if 2*len(matching(G))!=n:
        return {}
    V = set(G)
    dead = [(x,y) for x,y in G.edges if 2*len(matching(G.subgraph(V-{x,y})))!=n-2]
    G.remove_edges_from(dead)
    total = {0:()}
    for comp in nx.connected_components(G):
        pieces = []
        twin = {}
        owner = {}

        def divide(W,E):
            A = nx.Graph()
            A.add_nodes_from(sorted(W))
            A.add_edges_from(E.values())
            X = split_shore(A,stats)
            if X is None:
                for v in W:
                    owner[v] = len(pieces)
                pieces.append((W,E))
                return
            a = n+len(twin)
            twin[a],twin[a+1] = a+1,a
            for z,Y in ((a,X),(a+1,W-X)):
                sub = {i:(x if x in Y else z,y if y in Y else z)
                       for i,(x,y) in E.items() if x in Y or y in Y}
                divide(Y|{z},sub)

        divide(set(comp),{i:(x,y) for i,(x,y,w) in enumerate(edges)
                          if x in comp and G.has_edge(x,y)})

        def collect(id_,parent=None):
            W,E = pieces[id_]
            kids = {v:collect(owner[twin[v]],twin[v])
                    for v in sorted(W) if v in twin and v!=parent}
            local = []
            lift = []
            head = []
            name = {v:i for i,v in enumerate(sorted(W))}
            for i,(x,y) in E.items():
                options = [kids[v][i].values() for v in (x,y) if v in kids]
                for parts in product(*options):
                    M = frozenset([i]).union(*parts)
                    local.append((name[x],name[y],sum(edges[e][2] for e in M)))
                    lift.append(M)
                    head.append(i)
            table = {}
            for f in ([None] if parent is None else [i for i,e in E.items() if parent in e]):
                keep = [j for j,i in enumerate(head) if parent not in E[i] or i==f]
                rows = spectrum(len(W),[local[j] for j in keep],stats)
                assert rows
                table[f] = {}
                for cost,M in rows.items():
                    part = frozenset().union(*(lift[keep[j]] for j in M))
                    assert cost==sum(edges[i][2] for i in part)
                    table[f][cost] = part
            return table

        part = collect(0)[None]
        total = {x+y:A+tuple(B) for x,A in total.items() for y,B in part.items()}
    return total


def few_simple(n,edges):
    """Additional dependency on bvnspan.py and SymPy. Simple solid support."""
    from bvnspan import compress, decode
    G = nx.empty_graph(n)
    G.add_edges_from((u,v) for u,v,w in edges)
    if 2*len(matching(G))!=n:
        return {}
    w = {tuple(sorted((x,y))):z for x,y,z in edges}
    if len(w)!=len(edges):
        raise ValueError('expected a simple graph')
    code,info = compress(n,w)
    E = [(x,y,code[tuple(sorted((x,y)))]) for x,y,z in edges]
    return {int(decode(q,info)):M for q,M in solid(n,E).items()}


def test_solid(stats):
    rng = Random(71)
    for size in (3,4):
        # Expand every left vertex of K_3,3, or three of K_4,4, into a triangle.
        n = 2*size+6
        F = [(3*i+j,3*i+(j+1)%3) for i in range(3) for j in range(3)]
        F += [(3*i+j%3,9+j) for i in range(3) for j in range(size)]
        if size==4:
            F += [(13,9+j) for j in range(4)]
        for _ in range(5):
            E = [(x,y,rng.randrange(-2,3)) for x,y in F]
            E.append((*E[0][:2],0))
            check_solid(n,E,stats)
    F = [(x,y) for x,y in combinations(range(4),2) if (x,y)!=(0,1)]
    F += [(0,4),(4,5),(5,1)]
    for _ in range(10):
        E = [(x,y,rng.randint(-2,2)) for x,y in F]
        check_solid(6,E,stats)
    # Two components with a dead edge between them, and widely spaced totals.
    E = [(i+x,i+y,int((x,y)==(4,5))*10**40) for i in (0,6) for x,y in F]
    E.append((1,7,-10**50))
    check_solid(12,E,stats,True)
    # Two tetrahedra sharing an edge are bicritical with a two-cut.
    J = set(combinations(range(4),2)) | set(combinations((0,1,4,5),2))
    check_solid(6,[(x,y,rng.randint(-2,2)) for x,y in sorted(J)],stats)
    assert stats['2-cuts'] and stats['barriers']


def check_solid(n,E,stats,few=False):
    out = few_simple(n,E) if few else solid(n,E,stats)
    assert set(out)==brute(n,E)
    for q,M in out.items():
        assert sum(E[i][2] for i in M)==q
        assert sorted(v for i in M for v in E[i][:2])==list(range(n))
    stats['solid tests'] += 1


def brute(n,edges):
    @lru_cache(None)
    def values(V):
        if not V:
            return {0}
        a = min(V)
        return {w+q for x,y,w in edges if a in (x,y) and x in V and y in V
                for q in values(V-{x,y})}
    return values(frozenset(range(n)))


def test():
    rng = Random(257)
    stats = Counter()

    def check_boxes(D,S,k):
        # Independent simple-path search, including repeated targets.
        def linked(T,blocked):
            if not T:
                return True
            H = D.subgraph(set(D)-blocked)
            v = T[0]
            if v not in H:
                return False
            for s in S-blocked:
                paths = [[s]] if s==v else nx.all_simple_paths(H,s,v)
                for path in paths:
                    if linked(T[1:],blocked.union(path)):
                        return True
            return False

        cover = {T for box in boxes(D,S,[set(D)]*k,stats) for T in product(*box)}
        for T in product(D,repeat=k):
            assert (T in cover)==linked(T,set())
            stats['tuples'] += 1

    for _ in range(45):
        n = rng.randrange(2,7)
        D = nx.empty_graph(n,create_using=nx.DiGraph)
        D.add_edges_from((x,y) for x,y in product(D,repeat=2) if rng.random()<0.25)
        S = {x for x in D if rng.random()<0.55}
        check_boxes(D,S,rng.randrange(1,4))
    D = nx.empty_graph(10,create_using=nx.DiGraph)
    check_boxes(D,set(D),2)

    def check(n,E,b=None):
        sol = spectrum(n,E,stats) if b is None else reduced(b,E,stats)
        assert set(sol)==brute(n,E), (n,E,b,sol)
        for q,M in sol.items():
            assert sum(E[i][2] for i in M)==q
            assert sorted(v for i in M for v in E[i][:2])==list(range(n))
        stats['assignment' if b is None else 'supplied'] += 1

    for G in nx.graph_atlas_g():
        if len(G)%2 or len(G)>6:
            continue
        check(len(G),[(x,y,(x+2*y+len(G.edges))%3-1) for x,y in G.edges])
        stats['atlas'] += 1
    # A real downward cascade with same-level pairing, positive landing,
    # negative landing, zero landing, parallel alternatives and a dummy.
    b = [3,3,2,2,-2,1,1,-1,0,0]
    E = [(0,4,1),(1,2,3),(3,7,0),(5,8,1),(6,9,0),(0,4,0),
         (0,1,2),(2,4,0),(3,4,0),(2,7,1),(5,7,0),(6,7,0),
         (5,6,1),(8,9,0)]
    check(len(b),E,b)
    check(4,[],[2*10**60,-10**60,-10**60,0])
    check(4,[(0,1,0),(2,3,0),(0,3,1),(1,2,0)],
          [10**60,-10**60,10**60,1-10**60])
    for _ in range(130):
        n = rng.choice((2,4,6,8))
        b = [rng.randrange(-2,4) for _ in range(n)]
        E = [(x,y,rng.randrange(b[x]+b[y]+1)) for x,y in combinations(range(n),2)
             if b[x]+b[y]>=0 and rng.random()<0.55]
        check(n,E,b)
    for _ in range(140):
        n = rng.choice((0,2,4,6,8))
        E = [(x,y,rng.randrange(-2,3)) for x,y in combinations(range(n),2)
             if rng.random()<0.48]
        if E:
            E.append((*E[0][:2],rng.randrange(-3,4)))
        check(n,E)
    check(4,[(0,1,10**50),(2,3,-10**50),(0,2,0),(1,3,1)])
    for k in range(1,5):
        # Inflate the rim of an odd wheel.
        m = 2*k+1
        n = 3*m+1
        E = []
        for i in range(m):
            a = 3*i
            E.extend([(a,a+1,0),(a,a+2,0),(a+1,a+2,0),
                      (a,3*m,1),(a+2,3*((i+1)%m)+1,1)])
        assert brute(n,E)=={k+1,k+2}
        h,_,_ = certificate(n,E)
        assert sum(h)>=2*(k+1)
        G = nx.empty_graph(n)
        G.add_edges_from((u,v) for u,v,w in E)
        assert nx.node_connectivity(G)>=3
        assert all(len(matching(G.subgraph(set(G)-{u,v})))*2==n-2
                   for u,v in combinations(G,2))
        stats['bricks'] += 1
    assert all(stats[x] for x in ('partial hashes','strict to negative','positive pairs'))
    test_solid(stats)
    print(dict(stats))


if __name__=='__main__':
    test()

