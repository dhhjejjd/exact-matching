"""Python 3 with NetworkX. Labels 0..n-1. F pairs i with i xor 1."""
from itertools import combinations, permutations
from collections import deque
from random import Random
import networkx as nx


def odd_lap(H):
    best = None
    for s in H:
        prev = {(s,0):None}
        queue = deque(prev)
        while queue:
            u,b = queue.popleft()
            if (u,b)==(s,1):
                C = []
                z = (s,1)
                while prev[z] is not None:
                    C.append(z[0])
                    z = prev[z]
                if best is None or len(C)<len(best):
                    best = C
                break
            for v in H[u]:
                z = (v,1-b)
                if z not in prev:
                    prev[z] = (u,b)
                    queue.append(z)
    return best


def label(i,b):
    return i//2 if i<b else i


def candidates(H,C,h=0):
    # Last h labels fixed by A. Earlier labels paired consecutively.
    b = len(H)-h
    project = lambda i: label(i,b)
    assert len(C)==len(set(C))
    apex = set(range(b,len(H)))
    D = [x for x in C if x<b and x^1 not in C]
    assert len(D)==1+sum(x>=b for x in C)
    apex.update(project(i) for i in D)
    k = C.index(D[0])
    C = C[k:]+C[:k]
    R = []
    for i,x in enumerate(C):
        if project(x) not in apex:
            if C[i-1]!=(x^1):
                assert C[i+1]==(x^1)
                R.append(project(x))
    T = set(R)|apex
    G = nx.Graph()
    G.add_nodes_from(project(i) for i in H)
    G.add_edges_from((project(u),project(v)) for u,v in H.edges if project(u)!=project(v))
    chords = {tuple(sorted((R.index(u),R.index(v))))
              for u,v in G.subgraph(R).edges}
    for component in nx.connected_components(G.subgraph(set(G)-T)):
        hits = sorted(R.index(v) for v in nx.node_boundary(G,component) if v in R)
        assert len(hits)<=2
        if len(hits)==2:
            chords.add(tuple(hits))
    if len(R)<=2:
        yield T
        return

    def compatible(i,j):
        return all(not (i<a<j<b or a<i<b<j) for a,b in chords)

    assert all(compatible(i,j) for i,j in chords)
    for i,j in combinations(range(len(R)),2):
        if compatible(i,j):
            chords.add((i,j))
    for i,j,k in combinations(range(len(R)),3):
        if {(i,j),(j,k),(i,k)}<=chords:
            yield apex|{R[i],R[j],R[k]}


def lap_matching(n,C):
    Y = list(range(n))
    for i,j in zip(C,C[1:]+C[:1]):
        Y[i] = j
    return tuple(Y)


def pins(Y,B,h=0):
    return {(i,j) for i,j in enumerate(Y) if label(i,len(Y)-h) in B or label(j,len(Y)-h) in B}


def completion(H,F):
    n = len(H)
    rows,cols = {i for i,j in F},{j for i,j in F}
    G = nx.Graph()
    for i in H:
        if i not in rows:
            for j in [i,*H[i]]:
                if j not in cols:
                    G.add_edge(i,n+j,weight=int(i==j))
    M = nx.max_weight_matching(G,maxcardinality=True)
    assert len(M)+len(F)==n
    return sum(i==j for i,j in F)+sum(abs(i-j)==n for i,j in M)


def certificate(H):
    C = odd_lap(H)
    if C is None:
        return None
    Y = lap_matching(len(H),C)
    for B in candidates(H,C):
        F = pins(Y,B)
        if completion(H,F)==len(H)-len(C):
            assert len(F)<=12
            return F
    raise AssertionError('no certificate, check promise')


def direct(H,h=0):
    # Enumerate the actual perfect matchings; no contraction of F.
    n = len(H)
    P = {}
    for p in permutations(range(n)):
        if all(i==j or H.has_edge(i,j) for i,j in enumerate(p)):
            score = sum(i==j for i,j in enumerate(p))
            P[p] = score
            seen = set()
            for i in range(n):
                u,gain = i,0
                while u not in seen:
                    seen.add(u)
                    gain += (p[u]==u)-(u>=n-h)
                    u = p[u]^1 if p[u]<n-h else p[u]
                if gain>2 or gain<0:
                    return None
    return P


def small():
    n = 6
    base = [(i,i+1) for i in range(0,n,2)]
    free = sorted(set(combinations(range(n),2))-set(base))
    valid = tested = need_two = 0
    for mask in range(1<<len(free)):
        H = nx.Graph(base)
        H.add_edges_from(e for i,e in enumerate(free) if mask>>i&1)
        P = direct(H)
        if P is None:
            continue
        valid += 1
        C = odd_lap(H)
        y = max((w for w in P.values() if w%2),default=None)
        if y is None:
            assert C is None
            continue
        tested += 1
        Y = lap_matching(n,C)
        assert P[Y]==y
        assert any(max(w for p,w in P.items() if all(p[i]==j for i,j in pins(Y,B)))==y
                   for B in candidates(H,C))
        if all(any(x>y and r[i]==j for r,x in P.items())
               for p,w in P.items() if w==y for i,j in enumerate(p)):
            need_two += 1
    print('six labels: valid, opposite parity, no singleton',valid,tested,need_two)


def ring(r):
    H = nx.Graph([(0,1),(1,3)])
    nx.add_cycle(H,[0]+list(range(2,2*r+2)))
    return H


def check_flips(H):
    D = nx.DiGraph((u,v^1) for u in H for v in [u,*H[u]] if u!=v^1)
    for C in nx.simple_cycles(D):
        assert sum(x==(y^1) for x,y in zip(C,C[1:]+C[:1]))<=2


def large():
    for r in (7,13,25):
        H = ring(r)
        check_flips(H)
        assert nx.node_connectivity(H)==2
        assert len(odd_lap(H))==2*r+1
        assert completion(H,{(4,5),(5,6)})==1
        assert completion(H,certificate(H))==1
        # Replace the edge between the first two regular pairs by an
        # optional longer path. Its internal labels are paired in order.
        n = len(H)
        nx.add_path(H,[3,n,n+1,4])
        check_flips(H)
        assert completion(H,certificate(H))==3
    # Larger arbitrary graphs filtered by directly checking flips at A.
    rng = Random(327)
    passed = 0
    for _ in range(180):
        H = nx.Graph([(i,i+1) for i in range(0,8,2)])
        H.add_edges_from(e for e in combinations(range(8),2) if rng.random()<0.21)
        P = direct(H)
        if P is None or not any(w%2 for w in P.values()):
            continue
        F = certificate(H)
        assert max(w for p,w in P.items() if all(p[i]==j for i,j in F))==max(
            w for w in P.values() if w%2)
        passed += 1
    print('eight labels: tested',passed,'and large rings OK')


def fixed():
    rng = Random(51)
    tested = 0
    for n,h in ((7,1),(8,2)):
        for _ in range(100):
            H = nx.Graph()
            H.add_nodes_from(range(n))
            H.add_edges_from((i,i+1) for i in range(0,n-h,2))
            H.add_edges_from(e for e in combinations(range(n),2) if rng.random()<0.18)
            P = direct(H,h)
            if P is None or not any((n-w)%2 for w in P.values()):
                continue
            C = odd_lap(H)
            Y = lap_matching(n,C)
            assert P[Y]==max(w for w in P.values() if (n-w)%2)
            assert any(max(w for p,w in P.items() if all(p[i]==j for i,j in pins(Y,B,h)))==P[Y]
                       for B in candidates(H,C,h))
            tested += 1
    print('fixed labels: tested',tested)


if __name__=='__main__':
    small()
    large()
    fixed()

