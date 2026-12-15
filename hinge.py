"""Finite checks and local algorithms for hinge.md.
Python >=3.10 with NetworkX, assertions and the repository modules.
Simple integer-labelled graphs with a perfect matching.
"""
from collections import Counter
from itertools import combinations
from random import Random

import networkx as nx
from fourpin import edge, pf_of
from skewsite import P, inv, put, rank, zeros
from slotpivot import oracle, pm


def star(G, T, v):
    """Return a basis of old star coefficients and admissible new neighbors.
    None denotes a zero observed row, outside the rule's domain.
    """
    T = set(T)
    basis = oracle(G)
    if not basis({v}, T)[0]:
        return None
    cols = T | {v}
    keep = {v}
    for u in sorted(G[v]):
        if len(basis(keep | {u}, cols)[0]) > len(keep):
            keep.add(u)
    free = {u for u in set(G)-set(G[v])-{v}
            if len(basis(keep | {u}, cols)[0]) == len(keep)}
    return keep-{v}, free


def full_test(G, T):
    """Return a list certifying full image, or None if inconclusive."""
    T = set(T)
    basis = oracle(G)
    L = set()
    while len(L) < len(T)-1:
        for v in sorted(set(G)-L):
            if (len(basis(L | {v}, T)[0]) > len(L)
                    and len(basis(L | {v} | set(G[v]), T)[0]) == len(T)):
                L.add(v)
                break
        else:
            return None
    return sorted(L)


def sample(G, rng):
    return {edge(i, j):rng.randrange(1, P) for i,j in G.edges}


def matrix(V, w):
    A = zeros(len(V), len(V))
    for i, j in combinations(range(len(V)), 2):
        a, b = V[i], V[j]
        put(A, i, j, w.get(edge(a,b), 0)*(1 if a < b else -1))
    return A


def coeff(V, T, v, u, w):
    # Coefficient for oriented v->u, direct expansion over deleted pairs.
    out = []
    for S in [()]+list(combinations(T, 2)):
        L = [x for x in V if x not in S]
        if v not in L or u not in L:
            out.append(0)
        else:
            i, j = L.index(v), L.index(u)
            sign = (-1)**(i+j+1)*(1 if i < j else -1)
            out.append(sign*pf_of([x for x in L if x not in (u,v)], w) % P)
    return out


def wedge_rank(G, T, w):
    V = sorted(G)
    if not pf_of(V, w):
        return -1
    R = inv(matrix(V, w))
    return rank([[R[a][i]*R[b][j]-R[a][j]*R[b][i]
                  for i,j in combinations(T, 2)] for a,b in G.edges])


def check_stars(G, T, rng, counts):
    V = sorted(G)
    for v in V:
        rule = star(G, T, v)
        if rule is None:
            continue
        keep, free = rule
        counts['stars'] += 1
        counts['pruned edges'] += len(G[v])-len(keep)
        counts['additions'] += len(free)
        outside = set(V)-keep-{v}
        extended = set()
        for _ in range(5):
            w = sample(G, rng)
            rows = [coeff(V,T,v,u,w) for u in keep]
            if rank(rows) != len(keep):
                continue
            extended.update(u for u in outside
                            if rank(rows+[coeff(V,T,v,u,w)]) > len(keep))
            if extended == outside-set(G[v])-free:
                break
        assert rank(rows) == len(keep)
        assert extended == outside-set(G[v])-free
    L = full_test(G, T)
    if L is not None:
        counts['full certificates'] += 1
        assert any(wedge_rank(G,T,sample(G,rng)) == len(T)*(len(T)-1)//2
                   for _ in range(5))


def partial(V, G, T):
    """Enumerate all matchings exposing only pins, independently of helpers."""
    if not V:
        yield [], set()
        return
    i = min(V)
    if i in T:
        for M,S in partial(V-{i},G,T):
            yield M, S | {i}
    for j in V & set(G[i]):
        for M,S in partial(V-{i,j},G,T):
            yield [(i,j)]+M, S


def check_blocks(G, T, rng, counts):
    V = set(G)
    matchings = list(partial(V,G,set(T)))
    live = set().union(*(S for M,S in matchings))
    if not live:
        return
    A = nx.Graph()
    A.add_nodes_from(G)
    for M,S in matchings:
        A.add_edges_from(M)
    U = list(range(len(G),len(G)+2*((len(T)+5)//2)))
    A.add_edges_from(combinations(U,2))
    A.add_edges_from((u,i) for u in U for i in live)
    W = set(nx.node_connected_component(A,U[0]))-set(U)
    B = A.subgraph(W)
    basis = oracle(B)
    for i,j in combinations(W,2):
        yes = pm(A.subgraph((W | set(U))-{i,j}))
        assert yes == (len(basis({i,j},live)[0]) == 2)
        counts['row pairs'] += 1

    for size in range(3,len(W),2):
        for D in combinations(sorted(W),size):
            D = set(D)
            if any(len(S & D)+sum((a in D) != (b in D) for a,b in M) != 1
                   for M,S in matchings):
                continue
            blocks = [sorted(D)]+[[v] for v in sorted(W-D)]
            order = sum(blocks, [])
            for _ in range(10):
                w = sample(B, rng)
                if pf_of(order,w):
                    break
            else:
                raise AssertionError('singular samples')
            C = matrix(order,w)
            g = {v:(-1)**i*pf_of(L[:i]+L[i+1:],w) % P
                 for L in blocks for i,v in enumerate(L)}
            index = {v:i for i,L in enumerate(blocks) for v in L}
            K = zeros(len(blocks),len(blocks))
            for a,b in combinations(order,2):
                i,j = index[a],index[b]
                if i != j:
                    put(K,i,j,K[i][j]+g[a]*g[b]*C[order.index(a)][order.index(b)])
            wk = {(i,j):K[i][j] for i,j in combinations(range(len(K)),2)}
            assert pf_of(order,w) == pf_of(list(range(len(K))),wk)
            R, Q = inv(C), inv(K)
            for a,b in combinations(live,2):
                assert R[order.index(a)][order.index(b)] == g[a]*g[b]*Q[index[a]][index[b]] % P
            counts['tight shores'] += 1
            if len(D & live) >= 2:
                counts['copied pins'] += 1


def central_shore(A, U):
    """Find an ordinary nontrivial tight shore, or certify a brick.
    A is connected matching covered with the indicated helper clique.
    """
    V = set(A)
    cut = None
    for i,j in combinations(sorted(A),2):
        W = V-{i,j}
        B = A.subgraph(W)
        if not pm(B):
            # Gallai-Edmonds: vertices which some maximum matching misses.
            def size(H):
                return len(nx.max_weight_matching(H,maxcardinality=True))
            r = size(B)
            D = {v for v in W if size(B.subgraph(W-{v})) == r}
            barrier = {u for v in D for u in B[v]}-D
            groups = list(nx.connected_components(B.subgraph(W-barrier)))
            assert len(groups) == len(barrier)+2 and all(len(L)%2 for L in groups)
            cut = next(L for L in groups if len(L)>1)
            break
        if not nx.is_connected(B):
            # Usable once all pairs have passed the bicriticality test.
            cut = nx.node_connected_component(B,min(W)) | {i}
    if cut is None:
        return None
    if cut & U:
        cut = V-cut
    assert not cut & U and len(cut) >= 3 and len(cut)%2
    return cut


def reduce_body(G, T):
    """Return reduced simple graph and original pin -> current pin or None.
    The output map specifies the *closure* with free pin scalings.
    No numeric lifting here.
    """
    G = nx.Graph(G)
    assert not nx.number_of_selfloops(G) and pm(G)
    labels = {v:v for v in T}
    U = set(range(max(G,default=0)+1,max(G,default=0)+1+2*((len(labels)+5)//2)))
    while True:
        T = set(labels.values())-{None}
        A = G.copy()
        A.add_edges_from(combinations(U,2))
        A.add_edges_from((u,v) for u in U for v in T)
        V = set(A)
        # All helpers are symmetric. Test just one per terminal.
        dead = [(a,b) for a,b in G.edges if not pm(A.subgraph(V-{a,b}))]
        inactive = {v for v in T if not pm(A.subgraph(V-{v,min(U)}))}
        A.remove_edges_from(dead)
        A.remove_edges_from((u,v) for u in U for v in inactive)
        labels = {i:None if v in inactive else v for i,v in labels.items()}
        if all(v is None for v in labels.values()):
            return nx.Graph(), labels
        A = A.subgraph(nx.node_connected_component(A,min(U))).copy()
        while (D := central_shore(A,U)) is not None:
            b = min(D)
            adj = {x for v in D for x in A[v]}-D
            A.remove_nodes_from(D-{b})
            A.add_edges_from((b,x) for x in adj)
            labels = {i:b if v in D else v for i,v in labels.items()}
        G = A.subgraph(set(A)-U).copy()
        T = set(labels.values())-{None}
        for v in sorted(G):
            keep, _ = star(G,T,v)
            drop = set(G[v])-keep
            if drop:
                G.remove_edges_from((u,v) for u in drop)
                break
        else:
            return G, labels


def compare_four(G, T, counts):
    """Expand the output by paths and compare the four-pin classification."""
    from fourpin import slice_four
    B, labels = reduce_body(G,T)
    old = slice_four(G,T)
    pins = []
    for i,v in enumerate(T):
        a = max(G)+1+2*i
        pins.append(a)
        B.add_edge(a,a+1)
        if labels[v] is not None:
            B.add_edge(a+1,labels[v])
    new = slice_four(B,pins)
    def signature(data, names):
        d, _, _, support, rows = data
        return d, {(names.index(u), names.index(v)) for u,v in support}, len(rows)
    assert signature(old,T) == signature(new,pins)
    assert rank(old[4]+new[4]) == len(old[4])
    counts['four-pin reductions'] += 1


def tests():
    rng = Random(86204)
    counts = Counter()
    for n in (4,6,8):
        for _ in range(35):
            G = nx.empty_graph(n)
            G.add_edges_from((i,i+1) for i in range(0,n,2))
            G.add_edges_from(e for e in combinations(range(n),2) if rng.randrange(3)==0)
            T = rng.sample(range(n), rng.randint(2,min(5,n)))
            check_stars(G,T,rng,counts)
            check_blocks(G,T,rng,counts)
            if len(T)==4:
                compare_four(G,T,counts)
    # Many active pins with the same image in the contraction.
    G = nx.Graph([(0,1),(1,2),(2,3),(3,4),(4,5),(0,5)])
    check_blocks(G,[0,2,4,5],rng,counts)
    compare_four(G,[0,2,4,5],counts)
    for s in (2,4,6,8):
        # Every surviving four vertices admit a perfect matching.
        G = nx.complete_graph(s+4)
        G.remove_edges_from((i,i+1) for i in range(0,s+4,2))
        T = list(range(s))
        assert len(full_test(G,T)) == s-1
        assert any(wedge_rank(G,T,sample(G,rng)) == s*(s-1)//2
                   for _ in range(5))
        counts['dense examples'] += 1
    assert counts['copied pins'] and counts['pruned edges'] and counts['additions']
    print('local checks', sorted(counts.items()))


if __name__ == '__main__':
    tests()
