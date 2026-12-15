"""Two matching polytopes for Exact Matching. See colorpoly.md.

Reference implementation. The price search uses SciPy for proposals
only. The certified bounds and decision use integer arithmetic.
The default projection uses sparebox. The older width-dependent
method is available as project_width. Small inputs only.
"""
from collections import Counter
from itertools import combinations, product
from random import Random

import networkx as nx

from bladecore import perfect, regions, structure
from foldspan import boxes
from sparebox import project


def minus(H, X):
    return H.subgraph(set(H)-set(X))


def new(H, n):
    start = max(H, default=-1)+1
    V = list(range(start, start+n))
    H.add_nodes_from(V)
    return V


def project_width(H, P, L, t, cap, stats):
    """Yield (leading box, residual graph on all L plus private vertices).

    Uses nonnegative integer vertex names. The residual graph is
    matched after deleting a suffix Y contained in L.
    """
    from flowblade import width_basis
    if t == 0:
        yield (), H
        return
    K = H.copy()
    clique = set(new(K, len(H)+2+(t%2)))
    K.add_edges_from(combinations(clique, 2))
    K.add_edges_from(product(clique, L))
    Q, parts = regions(K, P)
    d = len(Q)-len(parts)
    if d < t or d > cap:
        return
    assert not clique.intersection(Q)
    sites = [S for S in parts if S.isdisjoint(clique)]
    assert all(S.isdisjoint(L) for S in sites)
    J = structure(K, Q, sites)
    marker = {i:-i-1 for i in range(len(sites))}
    M = nx.Graph()
    M.add_nodes_from(Q+list(marker.values()))
    for i,S in enumerate(sites):
        M.add_edges_from((marker[i],q) for v in S for q in J[v] if q in Q)
    def mates(G):
        A = list(set(G)-set(Q))
        return nx.bipartite.maximum_matching(G, top_nodes=A)
    if len(mates(M)) < 2*len(sites):
        return
    keep = width_basis(J, Q, sites, cuts=True)
    stats['active sites'] += len(keep)
    M.remove_nodes_from(marker[i] for i in keep)
    rest = set(M)-set(Q)
    pairing = mates(M)
    free = set(Q)-set(pairing)
    D = nx.DiGraph()
    D.add_nodes_from(Q)
    for z in rest:
        D.add_edges_from((q,pairing[z]) for q in M[z] if q != pairing[z])
    base = H.copy()
    for i,S in enumerate(sites):
        if i not in keep:
            base.remove_nodes_from(S)
    # Keep supplies. Those not reserved by the tail must meet their
    # shadows. A deleted L supply has to occupy a tail slot.
    seen = set()
    for domains in boxes(D, free, [P]*t+[Q]*(len(free)-t), stats):
        # Leading and tail positions are separately interchangeable.
        lead = tuple(sorted(tuple(sorted(B)) for B in domains[:t]))
        tail = tuple(sorted(tuple(sorted(B)) for B in domains[t:]))
        if (lead,tail) in seen:
            continue
        seen.add((lead,tail))
        R = base.copy()
        shadows = dict(zip(Q,new(R,len(Q))))
        R.add_edges_from(shadows.items())
        for z,allowed in zip(new(R,len(tail)),tail):
            R.add_edges_from((z,shadows[q]) for q in allowed)
        yield lead, R


def exposure(H, prices):
    """Maximize price of unmatched ports, mandating all nonports."""
    C = 1+2*sum(abs(x) for x in prices.values())
    G = H.copy()
    for u,v in G.edges:
        G[u][v]['weight'] = -prices.get(u,-C)-prices.get(v,-C)
    M = nx.max_weight_matching(G)
    X = set(H)-{v for e in M for v in e}
    if not X <= prices.keys():
        raise ValueError('no exposure')
    return sum(prices[v] for v in X), X


def propose(H, n):
    """Integer cutting-plane heuristic. Only the resulting prices matter."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    b = [1]*n
    lower = 0
    rows, rhs = [], []
    for _ in range(4*n+8):
        val,X = exposure(H, {**dict(enumerate(b)),
                             **{n+i:1-x for i,x in enumerate(b)}})
        if val <= lower:
            break
        rows.append([int(i in X)-int(n+i in X) for i in range(n)]+[-1])
        rhs.append(-len({x for x in X if x>=n}))
        limit = 2*n+2
        res = milp([0]*n+[1], integrality=1,
                   bounds=Bounds([-limit]*n+[0],[limit]*n+[n]),
                   constraints=LinearConstraint(rows,-np.inf,rhs),
                   options={'node_limit':1000})
        if not res.success:
            break
        b = [round(x) for x in res.x[:-1]]
        lower = round(res.x[-1])
    return b


def solve(n, blue, red, b=None, stats=None, projection=project):
    """Map all attainable counts to (blue pairs, red pairs) on 0..n-1."""
    blue,red = list(blue),list(red)
    if stats is None:
        stats = Counter()
    H = nx.Graph()
    H.add_nodes_from(range(n))
    H.add_edges_from(blue)
    H.add_edges_from(red)
    if not perfect(H):
        return {}
    H = nx.Graph()
    H.add_nodes_from(range(3*n))
    H.add_edges_from(blue)
    H.add_edges_from((2*n+i,2*n+j) for i,j in red)
    H.add_edges_from((n+i,2*n+i) for i in range(n))
    if b is None:
        b = propose(H,n)
    assert len(b)==n and all(isinstance(x,int) for x in b)
    prices = dict(enumerate(list(b)+[1-x for x in b]))
    B = exposure(H,prices)[0]
    stats['budget'] = B

    def mate(v):
        return (v+n)%(2*n)

    levels = []
    for h in sorted({x for x in prices.values() if x>0}, reverse=True):
        d = exposure(H,{v:int(x>=h)-int(x<=-h)
                        for v,x in prices.items()})[0]
        P = {v for v,x in prices.items() if x==h}
        levels.append((P,d))
    # Thresholds in gaps between occupied levels can have nonzero
    # maxima on unpaired exposures. They need no recursive step.
    assert all(d>=0 for P,d in levels) and sum(d for P,d in levels)<=B

    def visit(G, ports, j):
        if j == len(levels):
            if not perfect(G):
                return {}
            return {0:(set(),nx.max_weight_matching(G,maxcardinality=True))}
        P,cap = levels[j]
        L = ports-P
        later = L-{mate(v) for v in P}
        out = {}
        def branches(t):
            if t and len(P) <= cap+2:
                for fixed in combinations(P,t):
                    J = G.copy()
                    J.add_edges_from(zip(fixed,new(J,t)))
                    yield [(v,) for v in fixed],J
            else:
                yield from projection(G,P,L,t,cap,stats)

        for t in range(min(len(P),cap)+1):
            for lead,R in branches(t):
                R = R.copy()
                slots = new(R,t)
                for z,A in zip(slots,lead):
                    R.add_edges_from((z,mate(v)) for v in A)
                for k,(Y,M) in visit(R,later,j+1).items():
                    if k+t in out:
                        continue
                    other = {u:v for a,c in M for u,v in [(a,c),(c,a)]}
                    X = Y | {v for z in slots for v in (other[z],mate(other[z]))}
                    assert len(X)==2*(k+t)
                    F = nx.max_weight_matching(minus(G,X),maxcardinality=True)
                    assert len(F)*2+len(X)==len(G)
                    out[k+t] = X,F
        return out

    ans = {}
    for size,(X,M) in visit(H,set(prices),0).items():
        assert size%2==0
        S = X & set(range(n))
        assert X==S | {n+i for i in S}
        B0 = {tuple(sorted(e)) for e in M if max(e)<n}
        R0 = {tuple(sorted((u-2*n,v-2*n))) for u,v in M if min(u,v)>=2*n}
        assert len(R0)*2 == size
        ans[size//2] = B0,R0
    return ans


def brute(V, B, R):
    if not V:
        return {0}
    v = min(V)
    out = set()
    for u in V-{v}:
        for c,E in enumerate((B,R)):
            if (v,u) in E:
                out.update(k+c for k in brute(V-{v,u},B,R))
    return out


def verify(n, B, R, b=None):
    stats = Counter()
    ans = solve(n,B,R,b,stats)
    assert set(ans)==brute(set(range(n)),B,R)
    for k,(A,D) in ans.items():
        assert A<=B and D<=R and len(D)==k
        assert Counter(x for e in list(A)+list(D) for x in e)==Counter(range(n))
    return stats


def check():
    rng = Random(807)
    # Independent primal LP: enumerate all matchings of both colors.
    # Compare the marginal optimum to the price side of (1).
    from scipy.optimize import linprog
    for j in range(16):
        n = 6
        colors = [set(e for e in combinations(range(n),2) if rng.random()<p)
                  for p in (.43,.38)]
        colors[0].update([(0,1),(2,3),(4,5)])
        columns,objective = [],[]
        H = nx.Graph()
        H.add_nodes_from(range(3*n))
        for c,E in enumerate(colors):
            G = nx.Graph()
            G.add_nodes_from(range(n))
            G.add_edges_from(E)
            for size in range(0,n+1,2):
                for X in combinations(range(n),size):
                    if perfect(G.subgraph(X)):
                        columns.append([int(i in X) for i in range(n)]+[1-c,c])
                        objective.append(-size*c)
            H.add_edges_from((2*n*c+u,2*n*c+v) for u,v in E)
        H.add_edges_from((n+i,2*n+i) for i in range(n))
        lp = linprog(objective,A_eq=list(zip(*columns)),b_eq=[1]*(n+2))
        b = propose(H,n)
        budget,_ = exposure(H,dict(enumerate(b+[1-x for x in b])))
        assert lp.success and abs(lp.fun+budget)<1e-7
    rng = Random(807)
    tests = 0
    # Verify the complete relation on X,Y, not just existence.
    for _ in range(14):
        H = nx.gnp_random_graph(7,.36,seed=rng)
        P,L = set(range(3)),{3,4,5}
        for t in (1,2):
            rel = list(project(H,P,L,t,3,Counter()))
            for X in combinations(P,t):
                for r in range(4):
                    for Y in combinations(L,r):
                        found = any(all(any(a in S for a in X) for S in A)
                                    and perfect(minus(K,Y)) for A,K in rel)
                        assert found==perfect(minus(H,set(X)|set(Y)))
                        tests += 1
    # Force an active site. A triangle with three private exits can
    # consume every one of them, leaving the fourth supply exposed.
    H = nx.Graph([(0,4),(1,5),(2,6),(4,5),(5,6),(6,4)])
    H.add_node(3)
    stats = Counter()
    assert any(3 in A[0] and perfect(K) for A,K in project(
        H,{0,1,2,3},set(),1,4,stats))
    assert stats['active sites']
    # Alternating square, count one missing. Nonoptimal prices stress
    # mixed high directions and same-level mates.
    B,R = {(0,1),(2,3)},{(0,3),(1,2)}
    assert verify(4,B,R,[2,-1,1,0])['budget']>=4
    assert verify(4,B,R,[3]*4)['budget']==12
    B = set(combinations(range(8),2))
    R = {(0,i) for i in range(1,8)}
    for b in ([1,0,0,0,0,0,0,0],[2,1,1,0,0,0,0,0]):
        assert verify(8,B,R,b)['boxes']>0
    for i in range(24):
        n = 4 if i<14 else 6
        B,R = ({e for e in combinations(range(n),2) if rng.random()<a}
               for a in (.49,.35))
        verify(n,B,R,None if i%3 else [rng.randrange(-1,3) for _ in range(n)])
    print('Passed 16 LP comparisons,',tests,'suffix checks, active triangle,'
          ' square at two prices, two stars and 24 spectra.')


if __name__ == '__main__':
    check()
