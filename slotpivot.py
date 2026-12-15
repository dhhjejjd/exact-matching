"""Constrained deletion slots. Finite verifier, Python 3.10+, NetworkX.
Mixed Tutte minors use even factors. The original recursive path
enumeration is retained only as a small-instance reference.
"""
from functools import lru_cache
from itertools import combinations,product
from random import Random
from collections import Counter
import networkx as nx


def pm(G):
    return 2*len(nx.max_weight_matching(G,maxcardinality=True))==len(G)


def _odd_cycle(factor):
    """Components have in- and out-degree at most one."""
    succ = dict(factor)
    seen = set()
    for start in succ:
        if start in seen:
            continue
        pos = {}
        path = []
        u = start
        while u in succ and u not in seen:
            seen.add(u)
            pos[u] = len(path)
            path.append(u)
            u = succ[u]
        if u in pos and (len(path)-pos[u])%2:
            return path[pos[u]:]
    return None


def _augmenting_path(arcs,factor):
    # BFS in the split graph. A left copy traverses an unmatched
    # arc, a right copy traverses its unique matched predecessor.
    adj = {}
    for x,y in arcs:
        adj.setdefault(x,[]).append(y)
    pred = {y:x for x,y in factor}
    used = dict(factor)
    queue = [x for x in adj if x not in used]
    parent = dict.fromkeys(queue)
    seen = set()
    for x in queue:
        for y in adj[x]:
            if used.get(x)==y or y in seen:
                continue
            seen.add(y)
            if y in pred:
                parent[pred[y]] = (x,y)
                queue.append(pred[y])
                continue
            path = [(x,y)]
            while parent[x] is not None:
                prev,v = parent[x]
                path.extend([(x,v),(prev,v)])
                x = prev
            return path[::-1]
    return None


def _expand(factor,cycle,node,original):
    # Route through an even-length segment of the symmetric odd cycle.
    # The unused vertices form an even path, tiled by directed 2-cycles.
    lifted = {original[e] for e in factor}
    entry = next((original[x,y][1] for x,y in factor if y==node),None)
    exit_at = next((original[x,y][0] for x,y in factor if x==node),None)
    if entry is None:
        entry = cycle[0] if exit_at is None else exit_at
    if exit_at is None:
        exit_at = entry
    i = cycle.index(entry)
    order = cycle[i:]+cycle[:i]
    if order.index(exit_at)%2:
        order = order[:1]+order[:0:-1]
    j = order.index(exit_at)
    lifted.update(zip(order[:j],order[1:j+1]))
    for i in range(j+1,len(order),2):
        x,y = order[i:i+2]
        lifted.update(((x,y),(y,x)))
    return lifted


def _augment(arcs,factor):
    """Pap's Simple-Augment, Babenko arXiv:1004.2115, Algorithm 1.
    Uses the basic polynomial algorithm, not the accelerated version.
    Arcs are pairs of integers. Each contraction keeps one lift per
    parallel class since cardinality and cycle parity ignore multiplicity.
    """
    stack = []
    while True:
        path = _augmenting_path(arcs,factor)
        if path is None:
            return None
        # Stop at the first infeasible even prefix or the final odd step.
        for i in range(0,len(path),2):
            candidate = factor.symmetric_difference(path[i:i+2])
            cycle = _odd_cycle(candidate)
            if cycle is None:
                factor = candidate
                continue
            inside = set(cycle)
            node = min(cycle)
            original = {}
            for x,y in arcs:
                u = node if x in inside else x
                v = node if y in inside else y
                if u!=v:
                    original.setdefault((u,v),(x,y))
            stack.append((cycle,node,original))
            # Contract the last FEASIBLE factor, not the odd candidate.
            factor = {(node if x in inside else x,node if y in inside else y)
                      for x,y in factor if x not in inside or y not in inside}
            arcs = original.keys()
            break
        else:
            while stack:
                factor = _expand(factor,*stack.pop())
            return factor


def even_paths(G,A,B,R):
    """Perfect path-matching decision on disjoint A,B,R (undirected G).
    Cunningham, Theorem 20 and the even-factor reduction on pp. 536-537.
    A only sends, B only receives, and internal arcs are symmetric.
    """
    if len(A)!=len(B):
        return False
    if not A:
        return pm(G.subgraph(R))
    idx = {x:i for i,x in enumerate(G) if x in A or x in B or x in R}
    arcs = [(idx[x],idx[y]) for x in idx if x not in B
            for y in G[x] if y in idx and y not in A and x!=y]
    target = len(R)+len(A)
    factor = set()
    while len(factor)<target:
        larger = _augment(arcs,factor)
        if larger is None:
            return False
        assert len(larger)==len(factor)+1
        factor = larger
    return True


def _minor_backends(G):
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

    @lru_cache(None)
    def mixed(A,B,R):
        return even_paths(G,A,B,R) if A else perfect(R)
    return mixed,paths


def oracle(G):
    V = frozenset(G)
    mixed,_ = _minor_backends(G)

    def invminor(I,J):
        # Jacobi: complementary rows V-J and columns V-I.
        return mixed(I-J,J-I,V-(I|J))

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


def check_minors():
    """Optional differential tests. Run: python -c "import slotpivot as s; s.check_minors()" """
    counts = Counter()

    # A direct terminal arc and an isolated triangle have a support
    # permutation but no even factor of the required size.
    G = nx.Graph([(0,1),(2,3),(3,4),(4,2)])
    assert not even_paths(G,{0},{1},{2,3,4})
    for G in nx.graph_atlas_g():
        if len(G)>6:
            continue
        mixed,paths = _minor_backends(G)
        V = frozenset(G)
        for k in range(1,len(G)//2+1):
            for a in combinations(V,k):
                A = frozenset(a)
                for b in combinations(V-A,k):
                    B = frozenset(b)
                    R = V-A-B
                    assert mixed(A,B,R)==paths(A,B,R), (list(G.edges),A,B,R)
                    counts['atlas'] += 1
    rng = Random(883)
    for i in range(1200):
        n = rng.randrange(3,13)
        G = nx.empty_graph(n)
        density = rng.uniform(.08,.75)
        G.add_edges_from(e for e in combinations(G,2) if rng.random()<density)
        order = list(G)
        rng.shuffle(order)
        k = rng.randrange(1,n//2+1)
        A,B = frozenset(order[:k]),frozenset(order[k:2*k])
        R = frozenset(order[2*k:rng.randrange(2*k,n+1)])
        mixed,paths = _minor_backends(G)
        assert mixed(A,B,R)==paths(A,B,R), (list(G.edges),A,B,R)
        counts['random'] += 1
    print('minor comparisons',counts)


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

