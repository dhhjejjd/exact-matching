"""starweb.md, polynomial local rank tests and a raw slice of a projection.
Python >=3.10 with NetworkX and slotpivot.py. Enable assertions.
Weights refer to upper triangular entries in increasing label order.
"""
from itertools import combinations
from functools import lru_cache
import networkx as nx
from slotpivot import _augment, pm

P = 1000000007


def edge(a, b):
    return min(a,b), max(a,b)


def witness(G, I, J):
    """Edges of a unit forest giving a nonzero Tutte minor, or None."""
    I, J = set(I), set(J)
    assert len(I) == len(J)
    A, B, W = I-J, J-I, I & J
    if not A:
        M = nx.max_weight_matching(G.subgraph(W),maxcardinality=True)
        return {edge(*e) for e in M} if len(M)*2 == len(W) else None
    V = sorted(I | J)
    idx = {v:i for i,v in enumerate(V)}
    arcs = [(idx[i],idx[j]) for i in I for j in G[i] if j in J]
    factor = set()
    while len(factor) < len(I):
        factor = _augment(arcs, factor)
        if factor is None:
            return None
    H = nx.Graph()
    H.add_edges_from(edge(V[i],V[j]) for i,j in factor)
    used = set().union(*(nx.node_connected_component(H,i) for i in A))
    residual = witness(G,W-used,W-used)
    assert residual is not None
    return residual | {edge(i,j) for i,j in H.edges if i in used}


def entry(w, i, j):
    return w.get(edge(i,j),0)*(1 if i < j else -1) % P


def independent(A):
    """Indices of a basis of rows."""
    pivots = {}
    chosen = []
    for i, row in enumerate(A):
        b = [x % P for x in row]
        for j,a in enumerate(b):
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [x*pow(a,-1,P) % P for x in b]
                chosen.append(i)
                break
            b[:] = [(x-a*y) % P for x,y in zip(b,pivots[j])]
    return chosen


def invert(A):
    n = len(A)
    B = [row+[int(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        k = next(j for j in range(i,n) if B[j][i])
        B[i],B[k] = B[k],B[i]
        m = pow(B[i][i],-1,P)
        B[i] = [x*m % P for x in B[i]]
        for j in range(n):
            if i != j:
                B[j] = [(x-B[j][i]*y) % P for x,y in zip(B[j],B[i])]
    return [r[n:] for r in B]


def merge(G, tests):
    """Merge separate determinant witnesses by individual degree two."""
    assert 2*len(tests)<P
    pts = [{edge(*e):int(edge(*e) in F) for e in G.edges} for I,J,F in tests]
    for e in pts[0]:
        for a in range(2*len(tests)+1):
            for w in pts:
                w[e] = a
            if all(len(independent([[entry(w,i,j) for j in J] for i in I])) == len(I)
                   for w,(I,J,F) in zip(pts,tests)):
                break
        else:
            raise AssertionError('witness failure')
    return pts[0]


def raw_columns(G, T, pairs, w, include_body=False):
    """Derivative at K of every chosen oriented edge of C."""
    U = sorted(set(G)-set(T))
    R = invert([[entry(w,i,j) for j in U] for i in U])
    # Lift the pin unit vectors by -B^-1 Y.
    L = {(v,i):int(v==i) for v in T for i in T}
    for v,row in zip(U,R):
        for i in T:
            L[v,i] = -sum(a*entry(w,j,i) for j,a in zip(U,row)) % P
    return {edge(a,b):[(L[a,i]*L[b,j]-L[a,j]*L[b,i]) % P for i,j in pairs]
            for a,b in sorted(edge(*e) for e in G.edges)
            if include_body or a in T or b in T}


def slice_projection(G, pins):
    """Return support, candidates, retained coordinates, point and live edges.
    Raises ValueError outside the star hypothesis.
    """
    assert not G.is_directed() and not G.is_multigraph() and not nx.number_of_selfloops(G)
    T, V = set(pins), set(G)
    assert T <= V
    U = frozenset(V-T)
    tests = []

    def require(I,J):
        F = witness(G,I,J)
        assert F is not None
        tests.append((sorted(I),sorted(J),F))

    require(V,V)
    require(U,U)
    E = {edge(i,j) for i,j in combinations(T,2) if pm(G.subgraph(U | {i,j}))}

    @lru_cache(None)
    def minor(L, J):
        return witness(G,U,(U-L)|J) is not None

    def basis(i, S):
        L, J = frozenset(),frozenset()
        for j in sorted(S):
            for v in sorted((set(G[i]) & U)-L):
                if minor(L|{v},J|{j}):
                    L,J = L|{v},J|{j}
                    break
        return L,J

    arrows = {}
    for i in sorted(T):
        S = {j for j in T if edge(i,j) in E and not G.has_edge(i,j)}
        L,J = basis(i,S)
        if len(S)-len(J)>1:
            raise ValueError('star hypothesis fails')
        if L:
            require(U,(U-L)|J)
        arrows[i] = set()
        if len(S)>len(J):
            for j in S:
                W,K = basis(i,S-{j})
                if len(K)==len(J):
                    arrows[i].add(j)
                    require(U,(U-W)|K)
    mutual = nx.Graph()
    mutual.add_edges_from((i,j) for i in T for j in arrows[i] if i in arrows[j])
    candidates, keep = [],set(E)
    for S in nx.connected_components(mutual):
        if all(arrows[i]==set(mutual[i]) for i in S):
            M = sorted(edge(i,j) for i,j in mutual.subgraph(S).edges)
            candidates.append(M)
            if len(S)==3:
                for i,j in M:
                    require(U|{i,j},U|{i,j})
            else:
                keep.remove(M[0])
    w = merge(G,tests)
    keep = sorted(keep)
    cols = raw_columns(G,T,keep,w)
    names = list(cols)
    live = [names[i] for i in independent(list(cols.values()))]
    assert len(live)==len(keep)>=len(E)-len(T)//4
    return sorted(E), candidates, keep, w, live


def odd_slice(G, pins):
    """Section 5 under the stated odd pin promise, labels sorted."""
    T, V = set(pins), set(G)
    assert len(T)>=3 and len(T)%2 and T<=V
    tests = []
    for i in T:
        L = set(sorted(G[i])[:len(T)-1])
        I,J = V-(T-{i}), V-L
        tests.append((sorted(I),sorted(J),witness(G,I,J)))
    W = V-(T-{min(T)})
    for S in [V,W]:
        tests.append((sorted(S),sorted(S),witness(G,S,S)))
    assert all(F is not None for I,J,F in tests)
    w = merge(G,tests)
    order = sorted(V)
    idx = {u:i for i,u in enumerate(order)}
    R = invert([[entry(w,i,j) for j in order] for i in order])
    E = sorted(edge(*e) for e in G.edges)
    pairs = list(combinations(sorted(T),2))
    rows = [[R[idx[a]][idx[i]]*R[idx[b]][idx[j]]-
             R[idx[b]][idx[i]]*R[idx[a]][idx[j]] for i,j in pairs] for a,b in E]
    live = [E[i] for i in independent(rows)]
    assert len(live)==len(pairs)
    return w,live


def blocks(size, copies, fixed):
    """Cross determinants on four pins, or a cycle with free body weights."""
    s = size*copies
    G = nx.complete_graph(s)
    for k in range(copies):
        T = list(range(size*k,size*(k+1)))
        if fixed:
            assert size==4
            a = s+2*k
            G.add_edge(a,a+1)
            G.add_edges_from((v,a+(i%2)) for i,v in enumerate(T))
        else:
            for i in T:
                G.add_edge(i,s+2*i)
                G.add_edge(s+2*i,s+2*i+1)
        for i,j in zip(T,T[1:]+T[:1]):
            G.remove_edge(i,j)
            if not fixed:
                G.add_edge(s+2*i+1,s+2*j+1)
    return G,set(range(s))


def tests():
    from random import Random
    from collections import Counter
    count = Counter()
    rng = Random(2921)
    for n in (6,8,10):
        G = nx.complete_graph(n)
        G.remove_edges_from((i,i+1) for i in range(0,n,2))
        odd_slice(G,range(n-3))
        count['odd slices'] += 1
        E,M,S,w,live = slice_projection(G,[0,3]+list(range(4,n)))
        assert len(S)==len(E)
        count['even slices'] += 1
    for size,copies,fixed in [(4,1,True),(4,2,True),(3,2,False),(6,1,False)]:
        G,T = blocks(size,copies,fixed)
        E,M,S,w,live = slice_projection(G,T)
        assert len(M)==copies
        assert len(S)==len(E)-(copies if size>3 else 0)
        for _ in range(5):
            sample = {e:rng.randrange(1,P) for e in w}
            for body in [False,True]:
                A = raw_columns(G,T,E,sample,body)
                loss = copies if fixed or (not body and size%2==0) else 0
                assert len(independent(list(A.values())))==len(E)-loss
        print('size, copies, fixed relation, retained',size,copies,fixed,len(S))
    for n in [6,8,10]:
        for _ in range(12):
            G = nx.empty_graph(n)
            G.add_edges_from((i,i+1) for i in range(0,n,2))
            G.add_edges_from(e for e in combinations(G,2) if rng.randrange(3)==0)
            T = set(range(4 if n==6 else 6))
            try:
                E,M,S,w,live = slice_projection(G,T)
            except ValueError:
                count['outside hypothesis'] += 1
                continue
            # Compare Schur coordinates by an independent inverse calculation.
            R = invert([[entry(w,i,j) for j in G] for i in G])
            K = invert([r[:len(T)] for r in R[:len(T)]])
            U = sorted(set(G)-T)
            Q = invert([[entry(w,i,j) for j in U] for i in U])
            for i,j in combinations(sorted(T),2):
                val = entry(w,i,j)+sum(entry(w,a,i)*entry(w,b,j)*Q[k][l]
                                       for k,a in enumerate(U) for l,b in enumerate(U))
                assert K[i][j]==val%P
            count['passed'] += 1
    print(sorted(count.items()))


if __name__=='__main__':
    tests()
