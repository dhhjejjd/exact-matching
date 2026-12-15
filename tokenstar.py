"""Exact Matching on flat stars. See tokenstar.md. Python 3.10+, NetworkX.

Input: disjoint names (nonnegative integers), a hub set, sites
(U,V,blue,red), outside vertices and exterior edges. Blue edges
in a site are (positive or hub, negative). Exterior edges join
outside vertices or positive ports. Red edges join two positives.
"""
from itertools import combinations, product, permutations
from collections import defaultdict, Counter
from functools import cache
from random import Random
import networkx as nx


def pm(vertices, edges):
    G = nx.Graph()
    G.add_nodes_from(vertices)
    G.add_edges_from(edges)
    M = nx.max_weight_matching(G, maxcardinality=True)
    if len(M)*2 == len(G):
        return {u:v for a,b in M for u,v in [(a,b),(b,a)]}


def pairs(M):
    return {(u,v) for u,v in M.items() if u<v}


def local(site, T, exits, banned=None):
    U,V,B,R = site
    X = (U | V | T) - exits
    edges = [(a,b) for a,b in B if a in X]
    if banned is not None:
        edges.extend((a,b) for a,b in R if {a,b} <= X-banned)
    return pm(X,edges)


def subsets(S,k):
    return (frozenset(t) for t in combinations(sorted(S),k))


def full(site,H):
    U,V,B,R = site
    return {a for a in H if all((a,v) in B for v in V)}


def certified(site,H):
    U,V,B,R = site
    if any(local(site,set(),{f}) is None for f in U):
        return False
    if not R:
        return True
    A = full(site,H)

    def rank(X):
        G = nx.Graph()
        G.add_nodes_from(X | V)
        G.add_edges_from((u,v) for u,v in B if u in X)
        return len(nx.bipartite.maximum_matching(G,top_nodes=X))//2

    for T in subsets(H,3):
        if rank(T)<3:
            continue
        P = T-A
        if len(P)>2:
            return False
        if len(P)==2 and any(rank((U-{u,v}) | P)<len(U)-3+len(P)
                             for u,v in R):
            return False
    return True


def masks(n,k):
    bits = max(n-1,0).bit_length()
    for I in combinations(range(bits), min(bits,max(k-1,0))):
        yield sum(1<<i for i in I)


def palettes(U,t,p):
    if not p:
        yield frozenset()
        return
    for mask in masks(len(U),t):
        by = defaultdict(set)
        for i,u in enumerate(sorted(U)):
            by[i & mask].add(u)
        # A true solution has p distinct peeled names, separated
        # from one another and from its t-p red endpoints.
        for S in combinations(by.values(),p):
            yield frozenset().union(*S)


def profiles(site,T,r):
    """key (peeled hubs, possible single removals, palette index) -> (palette, approved)."""
    U,V,B,R = site
    if r>len(R) or len(T)>len(V):
        return {}
    out = {}
    if len(T)==2*r-1:
        if local(site,T,set(),set()) is not None:
            out[frozenset(),None,0] = (set(),set())
        return out
    p = len(T)-2*r
    for D in subsets(full(site,T),p):
        C = T-D
        for j,Q in enumerate(palettes(U,len(T),p)):
            A = {u for u in U if local(site,C,{u},Q) is not None}
            if A:
                L = frozenset(a for a in C if local(site,C-{a},set(),Q) is not None)
                # Keep every palette, since exterior neighbors vary.
                out[D,L,j] = (Q,A)
    return out


def blocks(H):
    """All disjoint paid groups with counts, remaining hubs unassigned."""
    if not H:
        yield [],frozenset()
        return
    a = min(H)
    for B,F in blocks(H-{a}):
        yield B,F | {a}
    for j in range(len(H)):
        for J in subsets(H-{a},j):
            T = J | {a}
            for B,F in blocks(H-T):
                for r in range(1,(len(T)+1)//2+1):
                    yield [(T,r)]+B,F


def reduce_branch(sites,W,external,F,groups,stats):
    """Lift even off-diagonal perfect matchings, one group per pool."""
    paid = {i for T,r,D,L,pool in groups for i in pool}
    nodes = set(W) | F
    edges = list(external)
    for i,(U,V,B,R) in enumerate(sites):
        nodes.update(U)
        if i not in paid:
            nodes.update(V)
            edges.extend((a,b) for a,b in B if a in U or a in F)
    ds,shadow,gate = [],{},{}

    def fresh():
        v = -1-len(nodes)
        nodes.add(v)
        return v

    for T,r,D,L,pool in groups:
        d = fresh()
        e = fresh() if L is not None else None
        ds.append((d,e))
        nodes.update(D)
        for i,(Q,A) in pool.items():
            m = fresh()
            edges.append((m,d))
            if e is not None:
                l,b = fresh(),fresh()
                gate[l] = i
                edges.extend([(l,b),(m,l),(e,l)])
            for u in sites[i][0]:
                s = fresh()
                shadow[s] = u
                edges.extend([(s,u),(s,b if u in A else m)])
                if u in Q:
                    edges.extend((s,a) for a in D)

    M = pm(nodes,edges)
    if M is None:
        return
    result = {(a,b) for a,b in pairs(M) if a>=0 and b>=0}
    for (T,r,D,L,pool),(d,e) in zip(groups,ds):
        C = T-D
        scratch = {}
        for i,(Q,A) in pool.items():
            U = sites[i][0]
            X = {u for u in U if M[u]>=0}
            scratch[i] = X,Q,A
        # Find the base exits by removing the shadows taken by peeled hubs.
        extra = {shadow[M[a]]:a for a in D}
        base = {i:X-extra.keys() for i,(X,Q,A) in scratch.items()}
        holes = [i for i,Y in base.items() if not Y]
        doubles = [i for i,Y in base.items() if len(Y)==2]
        assigned = {i:set() for i in pool}
        if doubles:
            i,j = holes[0],doubles[0]
            a = next(a for a in L if local(sites[j],{a},base[j]) is not None)
            assigned[i],assigned[j] = C-{a},{a}
            stats['split'] += 1
        elif L is None:
            i = holes[0]
            assigned[i] = C
        else:
            i = gate[M[e]]
            assigned[i] = C
        for j,(X,Q,A) in scratch.items():
            B = local(sites[j],assigned[j],base[j],Q if i==j else None)
            assert B is not None
            for u in X & extra.keys():
                v = B.pop(u)
                del B[v]
                a = extra[u]
                B[a],B[v] = v,a
                stats['peeled'] += 1
            result.update(pairs(B))
    return result


def solve(H,sites,W,external,stats=None):
    if stats is None:
        stats = Counter()
    H = frozenset(H)
    if not all(certified(site,H) for site in sites):
        raise ValueError("outside the certified star class")
    cache = {}
    result = {}
    for B,F in blocks(H):
        w = sum(r for T,r in B)
        if w in result:
            continue
        for mask in masks(len(sites),len(H)):
            colors = {i & mask for i in range(len(sites))}
            for chosen in permutations(colors,len(B)):
                options = []
                for color,(T,r) in zip(chosen,B):
                    pools = defaultdict(dict)
                    for i,site in enumerate(sites):
                        if i & mask != color:
                            continue
                        key = i,T,r
                        if key not in cache:
                            cache[key] = profiles(site,T,r)
                        for label,info in cache[key].items():
                            pools[label][i] = info
                    options.append([(T,r,D,L,pool) for (D,L,j),pool in pools.items()])
                for groups in product(*options):
                    M = reduce_branch(sites,W,external,F,groups,stats)
                    if M is not None:
                        result[w] = M
                        break
                if w in result:
                    break
            if w in result:
                break
    return result


def check(data):
    H,sites,W,external = data
    assert all(u!=v for u,v in external)
    vertices = set(H) | W
    red = set()
    blue = {tuple(sorted(e)) for e in external}
    for U,V,B,R in sites:
        vertices.update(U | V)
        red.update(tuple(sorted(e)) for e in R)
        blue.update(tuple(sorted(e)) for e in B)
    assert not blue & red
    adj = {v:[] for v in vertices}
    for a,b in red | blue:
        adj[a].append(b)
        adj[b].append(a)

    @cache
    def brute(X):
        if not X:
            return {0}
        v = min(X,key=lambda x:len(adj[x]))
        return {w+int(tuple(sorted((v,u))) in red)
                for u in adj[v] if u in X for w in brute(X-{u,v})}

    found = solve(*data)
    assert found.keys()==brute(frozenset(vertices)),data
    brute.cache_clear()
    for w,M in found.items():
        assert len(M & red)==w and M<=blue | red
        assert len(M)*2==len(vertices) and set().union(*map(set,M))==vertices
    return set(found)


def example(h,n,d,mode):
    H = set(range(h))
    sites = []
    for i in range(n):
        k = h+i*(2*d+1)
        U,V = set(range(k,k+d+1)),set(range(k+d+1,k+2*d+1))
        B = set(product(U,V))
        B.update(product(H,sorted(V)[:mode]))
        sites.append((U,V,B,{(k,k+1)}))
    return H,sites


def tests():
    H,S = example(2,2,2,2)
    # Force the two dummies apart. The singleton A is the last port.
    leaves = {12,13}
    out = [(12,7),(13,9)]
    pool = {i:(set(),{4+5*i}) for i in range(2)}
    stats = Counter()
    M = reduce_branch(S,leaves,out,set(),[(H,1,set(),H,pool)],stats)
    assert stats['split']==1 and M is not None and len(M)==7
    assert check((H,S,leaves,out))=={1}

    # Two restricted hits and a universal. Force a split and peel together.
    H,S = example(3,2,3,0)
    pool = {}
    for i,(U,V,B,R) in enumerate(S):
        B.update([(0,min(V)),(1,min(V)+1)])
        B.update((2,v) for v in V)
        pool[i] = ({max(U)},{max(U)-1,max(U)})
    leaves = {17,18,19}
    out = [(17,10),(18,12),(19,13)]
    stats = Counter()
    M = reduce_branch(S,leaves,out,set(),[(H,1,{2},{0,1},pool)],stats)
    assert stats['split']==stats['peeled']==1
    assert len(M)==10 and set().union(*map(set,M))==set(range(20))
    assert check((H,S,leaves,out))=={1}
    for mode in (1,2):
        H,S = example(2,4,2,mode)
        out = [(a,b) for i,j in combinations(range(4),2)
               for a,b in product(S[i][0],S[j][0])]
        assert check((H,S,set(),out))=={0,1,2}

    # Full peeling, and a clash if the forced exterior used a red endpoint.
    for h,r in [(3,1),(4,1),(5,2)]:
        H,S = example(h,1,h,h)
        U,V,B,R = S[0]
        if r==2:
            R.add((h+2,h+3))
        W = set(range(4*h,4*h+1+h-2*r))
        stats = Counter()
        out = list(zip(sorted(W),sorted(U)[2*r:]))
        assert check((H,S,W,out))=={r}
        solve(H,S,W,out,stats)
        assert stats['peeled']==h-2*r
        assert not check((H,S,W,[(out[0][0],h)]+out[1:]))

    # Both scattered sites need hub 0. The unguarded relaxation accepts.
    H = set(range(3))
    S = []
    for i in range(3):
        k = 3+7*i
        B = {(u,k+4+j) for j in H for u in (j,k+j,k+j+1)}
        S.append((set(range(k,k+4)),set(range(k+4,k+7)),B,{(k+2,k+3)}))
    out = list(zip(range(24,28),[10,11,17,18]))
    assert pm(range(28),[e for U,V,B,R in S for e in B | R]+out) is None
    assert not certified(S[0],H)
    # Making C universal fixes the first triple condition but not rank.
    U,V,B,R = S[0]
    assert not certified((U,V,B | {(2,v) for v in V},R),H)
    assert local(S[0],H,{3,4},set()) is not None
    for i in (1,2):
        k = 3+7*i
        assert [a for a in H if local(S[i],{a},{k,k+1}) is not None]==[0]

    rng = Random(1783)
    counts = Counter()
    for trial in range(220):
        h = rng.randrange(5)
        n = rng.randint(1,3)
        d = rng.randint(1,4)
        H,S = example(h,n,d,0)
        for i,(U,V,B,R) in enumerate(S):
            a = sorted(U)
            b = sorted(V)
            B = {(v,w) for j,w in enumerate(b) for v in a[j:j+2]}
            B.update(e for e in product(U,V) if rng.random()<0.27)
            if trial%3==0:
                B.update(e for e in product(H,b[:2]) if rng.random()<0.73)
            else:
                B.update(e for e in product(H,b) if rng.random()<0.7 or e[0]>0)
            R = {e for e in combinations(a,2) if rng.random()<0.46}
            S[i] = (U,V,B,R)
        W = set(range(50,50+((h+n)%2)+2*rng.randrange(2)))
        parts = [s[0] for s in S]+[{u} for u in W]
        out = [e for X,Y in combinations(parts,2) for e in product(X,Y)
               if rng.random()<0.26]
        if not all(certified(s,H) for s in S):
            continue
        counts['compared'] += 1
        counts['feasible'] += bool(check((H,S,W,out)))
    print('split, both hub patterns, peeling, collisions, obstruction OK',counts)


if __name__=='__main__':
    tests()

