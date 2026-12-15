"""Deterministic two-level odd-site localization. See petalspan.md.
Needs bladecore.py, foldspan.py and NetworkX. No field sampling.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random
import networkx as nx

from bladecore import (contacts, masks, perfect, regions, small_cluster,
                       structure, test, transform)
from foldspan import reduced


def surplus(Q, sites, N, i):
    I,W = small_cluster(Q,sites,N,i)
    return len(W)-len(I)


def decomposition(Q, sites, N):
    """Return high sites and pairs (supply block, low site indices) or None."""
    r = len(Q)-len(sites)
    high = {i for i in range(len(sites)) if surplus(Q,sites,N,i) == r}
    B = nx.Graph()
    B.add_nodes_from(Q)
    for i,P in enumerate(N):
        if i not in high:
            z = ('site',i)
            B.add_node(z)
            B.add_edges_from((z,q) for q in set().union(*P.values()))
    parts = []
    for V in nx.connected_components(B):
        W = sorted(V & set(Q))
        I = sorted(i for _,i in V-set(W))
        d = len(W)-len(I)
        S = [sites[i] for i in I]
        M = [N[i] for i in I]
        if d > r or any(surplus(W,S,M,j) != d for j in range(len(I))):
            return None
        parts.append((W,I))
    return high,parts


def triples(H,D,P):
    """Possible triples with three specific physical exits, deduplicated."""
    out = set()
    for U in combinations(P,3):
        if perfect(H.subgraph(D-set(U))):
            for X in product(*(P[v] for v in U)):
                if len(set(X)) == 3:
                    out.add(tuple(sorted(X)))
    return sorted(out)


def sweep(H,N,sites,active,parts,r,stats):
    """Compress high sites, given projected supply blocks of local ranks d."""
    R = r*(r-1)//2
    if not R or not active:
        return set()
    limit = 7*R
    block = {q:j for j,(W,d) in enumerate(parts) for q in W}
    dim = [d for _,d in parts]
    records = defaultdict(list)
    for i in sorted(active):
        for X in triples(H,sites[i],N[i]):
            groups = tuple(block[q] for q in X)
            if any(k>dim[g] for g,k in Counter(groups).items()):
                continue
            # Equality pattern of block names in the three positions.
            shape = tuple(groups.index(g) for g in groups)
            records[shape].append((i,groups,X))

    pool = set(active)
    keep = set()
    previous = None
    for _ in range(R+1):
        stats['rounds'] += 1
        roots,drop = set(),set()
        patterns = set()

        def visit(rows,F,K):
            # F and K are fixed block IDs and fixed supply labels.
            # Their positions agree throughout the node.
            if not rows or all(g in F for g in rows[0][1]):
                return
            chosen,B,X = set(),set(),set()
            for i,G,U in rows:
                if i in chosen or B.intersection(G) or X.intersection(U):
                    continue
                chosen.add(i)
                B.update(set(G)-F)
                X.update(set(U)-K)
                if len(chosen) == limit:
                    keep.update(chosen)
                    patterns.add(tuple((g if g in F else None,
                                        q if q in K else None) for g,q in zip(G,U)))
                    stats['rich'] += 1
                    return
            drop.update(chosen)
            children = defaultdict(list)
            for row in rows:
                i,G,U = row
                if i in chosen:
                    continue
                for k in range(3):
                    if G[k] in B or U[k] in X:
                        # Fixing a label fixes its block too.
                        key = (k,G[k],U[k] if U[k] in X else None)
                        children[key].append(row)
                        break
                else:
                    raise AssertionError('nonmaximal packing')
            for (_,g,q),child in children.items():
                roots.add(g)
                visit(child,F|{g},K if q is None else K|{q})

        for rows in records.values():
            visit([a for a in rows if a[0] in pool],set(),set())
        for i in pool:
            if all(block[q] in roots or not dim[block[q]]
                   for values in N[i].values() for q in values):
                drop.add(i)
        keep.update(drop)
        pool.difference_update(drop)
        if not drop or not pool or previous == patterns:
            break
        previous = patterns
    return keep


def localize(H,Q,sites,stats=None):
    """Assume saturable markers. Fall back to all sites outside the class."""
    if stats is None:
        stats = Counter()
    N = contacts(H,Q,sites)
    r = len(Q)-len(sites)
    if r < 2:
        return set()
    data = decomposition(Q,sites,N)
    if data is None:
        stats['fallback'] += 1
        return set(range(len(sites)))
    high,parts = data
    R = r*(r-1)//2
    representatives = []
    live = []
    for W,I in parts:
        d = len(W)-len(I)
        if d < 2 or not I:
            continue
        S = [sites[i] for i in I]
        M = [N[i] for i in I]
        for j,i in enumerate(I):
            if test(H,W,S,M,j):
                representatives.append(i)
                live.append((W,I,d))
                break
        if len(representatives) == R:
            stats['independent blocks'] += 1
            return set(representatives)
    keep = set()
    for W,I,d in live:
        keep.update(sweep(H,N,sites,I,[([q],1) for q in W],d,stats))
    dims = [(W,len(W)-len(I)) for W,I in parts]
    keep.update(sweep(H,N,sites,high,dims,r,stats))
    return keep


def restrict(H,Q,sites,J):
    return transform(H,Q,sites,[('whole' if i in J else 'marker',None)
                                for i in range(len(sites))])


def solve(n,blue,red,stats=None):
    """List all red counts with original edge witnesses. Simple per color."""
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(blue)
    G.add_edges_from(red)
    if not perfect(G):
        return {}
    T = {v for edge in red for v in edge}
    Q,sites = regions(G,T)
    H = structure(G,Q,sites)
    J = localize(H,Q,sites,stats)
    F = restrict(H,Q,sites,J)
    S = set().union(*sites)
    F.add_nodes_from(set(G)-S-set(Q),h=0)
    index = {x:i for i,x in enumerate(F)}
    b = [F.nodes[x]['h'] for x in F]
    E = [(x,y,0,True) for x,y in F.edges]
    E.extend((x,y,c,False) for c,L in enumerate((blue,red)) for x,y in L
             if x not in S and y not in S)
    res = reduced(b,[(index[x],index[y],c) for x,y,c,_ in E])
    ans = {}
    for k,ids in res.items():
        outside = [(x,y,c) for j in ids for x,y,c,local in [E[j]] if not local]
        used = {v for x,y,_ in outside for v in (x,y)}
        P = H.subgraph(S | (set(Q)-used))
        M = nx.max_weight_matching(P,maxcardinality=True)
        assert 2*len(M) == len(P)
        ans[k] = (list(M)+[(x,y) for x,y,c in outside if not c],
                  [(x,y) for x,y,c in outside if c])
    return ans


def check():
    from bladecore import brute
    rng = Random(191015)
    counts = Counter()

    def instance(n,lists):
        H = nx.Graph()
        H.add_nodes_from(range(n))
        sites = []
        for P in lists:
            V = list(range(len(H),len(H)+len(P)))
            if len(V)>1:
                nx.add_cycle(H,V)
            H.add_edges_from((v,q) for v,L in zip(V,P) for q in L)
            sites.append(set(V))
        return H,list(range(n)),sites

    def compare(n,lists,large=False):
        H,Q,S = instance(n,lists)
        local = Counter()
        J = localize(H,Q,S,local)
        counts.update(local)
        F = restrict(H,Q,S,J)
        if not large:
            assert masks(H,Q) == masks(F,Q)
            counts['all masks'] += 1
        else:
            assert local['rich'] and len(J) < len(S)
            assert not local['fallback']
            for k in range(n-len(S),-1,-2):
                for _ in range(5):
                    omitted = set(rng.sample(Q,k))
                    assert perfect(H.subgraph(set(H)-omitted)) == perfect(
                        F.subgraph(set(F)-omitted))
                    counts['sample masks'] += 1
            print('Large case',len(S),'to',len(J),dict(local))
        return local

    # Three independent low triangle blocks and three universal rows.
    L = [[[i],[i+1],[i+2]] for i in (0,3,6)]+[[range(9)] for _ in range(3)]
    assert compare(9,L)['independent blocks']
    # Some uniform and nonuniform small instances, with a baseline by design.
    for _ in range(44):
        n = rng.randrange(3,8)
        m = rng.randrange(1,n)
        L = []
        for i in range(m):
            P = [{q for q in range(n) if rng.random()<.24}
                 for _ in range(rng.choice((1,3,5)))]
            P[0].add(i)
            L.append(P)
        compare(n,L)
    # A rich packing without a root, including every possible omitted mask
    # of size zero or two in a separate small instance.
    t = 9
    n = 3*t
    L = [[[3*i],[3*i+1],[3*i+2]] for i in range(t)]
    L.extend([[range(n)] for _ in range(2*t-2)])
    H,Q,S = instance(n,L)
    J = localize(H,Q,S,counts)
    assert len(J) == 7
    F = restrict(H,Q,S,J)
    for X in [()]+list(combinations(Q,2)):
        assert perfect(H.subgraph(set(H)-set(X))) == perfect(F.subgraph(set(F)-set(X)))
        counts['bounded omissions'] += 1
    # Four shared supplies and arbitrarily many hard pentagons.
    t = 60
    compare(4+t,[[[4+i],[0],[1],[2],[3]] for i in range(t)],True)
    # A variable label in one fixed rank-two block. The other supplies
    # are a shared singleton block and a private singleton per high site.
    t = 30
    L = [[range(t+2)] for _ in range(t)]
    L.extend([[(i,i+1),[t+2],[t+3+i]] for i in range(t)])
    compare(2*t+3,L,True)
    for _ in range(56):
        n = rng.choice((2,4,6,8,10))
        edges = list(combinations(range(n),2))
        B = [e for e in edges if rng.random()<.38]
        R = [e for e in edges if rng.random()<.19][:3]
        E = [(u,v,c) for c,L in enumerate((B,R)) for u,v in L]
        A = solve(n,B,R,counts)
        assert set(A) == brute(set(range(n)),E)
        for k,(U,V) in A.items():
            assert len(V) == k
            assert sorted(v for edge in U+V for v in edge) == list(range(n))
            for L,M in [(U,B),(V,R)]:
                assert all((x,y) in M or (y,x) in M for x,y in L)
        counts['graphs'] += 1
    print('Passed',dict(counts))


if __name__ == '__main__':
    check()

