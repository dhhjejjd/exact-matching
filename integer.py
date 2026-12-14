"""Exact weight on simple undirected graphs. Requires NetworkX 3.x.

Keys of weights are sorted integer vertex pairs. Supply a valid
single-cycle change bound D. No such promise is checked here.
"""
from itertools import combinations
import networkx as nx


def nodes(M):
    return {v for e in M for v in e}


def val(M,w):
    return sum(w[e] for e in M)


def cycles(A,B):
    adj = {}
    for e in sorted(A^B):
        for v in e:
            adj.setdefault(v,[]).append(e)
    while adj:
        start = x = next(iter(adj))
        C = set()
        while True:
            pair = adj.pop(x)
            e = next(e for e in pair if e not in C)
            C.add(e)
            x = e[0]+e[1]-x
            if x==start:
                break
        yield frozenset(C)


def extreme(V,w,high=False):
    G = nx.Graph()
    G.add_nodes_from(sorted(V))
    G.add_weighted_edges_from((i,j,c if high else -c) for (i,j),c in sorted(w.items()))
    M = frozenset(tuple(sorted(e)) for comp in nx.connected_components(G)
                  for e in nx.max_weight_matching(G.subgraph(comp),maxcardinality=True))
    return M if len(M)*2==len(V) else None


def remove(w,U):
    return {e:c for e,c in w.items() if e[0] not in U and e[1] not in U}


def end_search(V,w,h,high=False):
    # Depth in forced edges. Skip incompatible partial matchings.
    stack = [(V,w,frozenset(),2*h,None)]
    while stack:
        V,w,F,left,last = stack.pop()
        M = extreme(V,w,high)
        if M is None:
            continue
        yield F|M
        if left:
            # All unused edges remain allowed in completions.
            for e in sorted(w,reverse=True):
                if last is None or last<e:
                    U = set(e)
                    stack.append((V-U,remove(w,U),F|{e},left-1,e))


def prune(gains,D):
    d = 1
    ids = [i for i,g in enumerate(gains) if g]
    while True:
        R = D//d
        for q in range(2,R+1):
            bad = [i for i in ids if gains[i]%(d*q)]
            if sum(gains[i] for i in bad)<(2*(d-1)+102*R)*D:
                ids = [i for i in ids if gains[i]%(d*q)==0]
                d *= q
                break
        else:
            return d,ids


def subset(gains,target):
    if target<0:
        return None
    prev = {0:None}
    for i,x in enumerate(gains):
        if target in prev:
            break
        for s in list(prev):
            if s+x<=target:
                prev.setdefault(s+x,(s,i))
    if target not in prev:
        return None
    out = []
    while target:
        target,i = prev[target]
        out.append(i)
    return out


def solve(vertices,w,k,D):
    if D<1:
        raise ValueError("D must be positive")
    V = set(vertices)
    A = extreme(V,w)
    if A is None:
        return None
    B = extreme(V,w,True)
    a,b = val(A,w),val(B,w)
    if not a<=k<=b:
        return None
    gap = min(k-a,b-k)
    if gap<=320*D*D:
        return next((M for M in end_search(V,w,gap,b-k<k-a) if val(M,w)==k),None)
    C = list(cycles(A,B))
    gains = [val(B&c,w)-val(A&c,w) for c in C]
    d,ids = prune(gains,D)
    for t in range(min(len(ids),2*(d-1)*D//d)+1):
        for bad in combinations(ids,t):
            clean = [i for i in ids if i not in bad]
            fixed = frozenset(e for i in clean for e in C[i]&A)
            U = nodes(fixed)
            for M in end_search(V-U,remove(w,U),(d-1)*D):
                Y = fixed|M
                s = val(Y,w)
                if s>a+(d-1)*D or (s-k)%d:
                    continue
                choice = subset([gains[i] for i in clean],k-s)
                if choice is not None:
                    for j in choice:
                        Y ^= C[clean[j]]
                    return Y
    return None

