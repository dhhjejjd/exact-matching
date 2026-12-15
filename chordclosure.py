"""Finite checker for chordclosure.md. Python 3.10+, NetworkX, SymPy.
Uses a finite grid and direct profile enumeration in place of fixed-dimensional
integer optimization. Each block is a pair of shores (identical for cliques).
"""
from collections import Counter, deque
from itertools import combinations, product
from random import Random

import networkx as nx
from sympy import Matrix

BLUE, SLOT = -1, -2
stats = Counter()


def pair(u, v):
    return (min(u,v), max(u,v))


def roles(n, blue, blocks):
    R = {e:set() for e in combinations(range(n), 2)}
    for e in blue:
        R[e].add(BLUE)
    for i, (L,Ri) in enumerate(blocks):
        for u,v in product(L,Ri):
            if u != v:
                R[pair(u,v)].add(i)
    return R


def weight(P):
    return sum(h >= 0 for h in P.values())


def all_matchings(V, R):
    if not V:
        yield {}
        return
    u = min(V)
    for v in sorted(V-{u}):
        for h in sorted(R[u,v]):
            for P in all_matchings(V-{u,v}, R):
                P[u,v] = h
                yield P


def expand(n, R, blocks, B, quotas):
    allowed = {e:C.difference(B) for e,C in R.items()}
    m = n
    slots = []
    for i, t in quotas.items():
        for _ in range(t):
            slots.append((m, m+1, i))
            for j, shore in enumerate(blocks[i]):
                for v in shore:
                    allowed[v,m+j] = {SLOT}
            m += 2
    return m, allowed, slots


def extremum(m, allowed, high):
    G = nx.Graph()
    G.add_nodes_from(range(m))
    for (u,v), C in allowed.items():
        if C:
            h = (max if high else min)(C)
            G.add_edge(u, v, weight=int(h >= 0) * (1 if high else -1), role=h)
    M = nx.max_weight_matching(G, maxcardinality=True)
    if len(M)*2 == m:
        return {pair(u,v):G[u][v]['role'] for u,v in M}
    return None


def mates(P):
    return {a:b for u,v in P for a,b in ((u,v),(v,u))}


def lift(P, slots):
    z = mates(P)
    out = {e:h for e,h in P.items() if h != SLOT}
    for a,b,i in slots:
        out[pair(z[a],z[b])] = i
    return out


def crossing(P, Q, k):
    """Change one component at a time. Parallel color choices give 2-cycles."""
    lo, hi = mates(P), mates(Q)
    unseen = set(lo)
    A = P.copy()
    while unseen:
        x = min(unseen)
        walk = []
        while x in unseen:
            y = hi[x]
            walk.append((x,y))
            unseen.difference_update((x,y))
            x = lo[y]
        C = A.copy()
        for x,y in walk:
            del C[pair(y,lo[y])]
        for x,y in walk:
            C[pair(x,y)] = Q[pair(x,y)]
        if weight(C) >= k:
            return A, C, walk
        A = C
    raise AssertionError('no crossing')


def interpolate(P, Q, k, allowed, D):
    """Return (matching, None) or (None, pair of obstruction labels)."""
    vertices = sorted(mates(P))
    while True:
        assert weight(P) <= k <= weight(Q)
        if weight(P) == k:
            return P, None
        if weight(Q) == k:
            return Q, None
        P, Q, walk = crossing(P, Q, k)
        assert not D.intersection(Q.values())
        if weight(Q) == k:
            return Q, None
        m = len(walk)
        q = [pair(x,y) for x,y in walk]
        p = [pair(walk[t][1], walk[(t+1)%m][0]) for t in range(m)]
        height, hits = 0, []
        for t in range(m):
            delta = int(Q[q[t]] >= 0) - int(P[p[t]] >= 0)
            if height == len(hits) and delta == 1:
                hits.append(t)
                if len(hits) == 2:
                    break
            height += delta
        i, j = hits
        a,b = walk[i]
        c,d = walk[j]
        prev_gap = weight(Q)-weight(P)

        def red(e):
            return next((h for h in sorted(allowed[e]) if h >= 0), None)

        choices = [(q[i],q[j]), (pair(a,c),pair(b,d)), (pair(a,d),pair(b,c))]
        mixed = next(((e,f) for x,y in choices for e,f in ((x,y),(y,x))
                      if red(e) is not None and BLUE in allowed[f]), None)
        if mixed:
            e,f = mixed
            del Q[q[i]], Q[q[j]]
            Q[e], Q[f] = red(e), BLUE
            stats['mixed'] += 1
        elif red(pair(a,d)) is not None:
            for t in range(i,j+1):
                del Q[q[t]]
            for t in range(i,j):
                Q[p[t]] = P[p[t]]
            Q[pair(a,d)] = red(pair(a,d))
            stats['upper chord'] += 1
        elif red(pair(b,c)) is not None:
            for t in range(i,j):
                del P[p[t]]
            for t in range(i+1,j):
                P[q[t]] = Q[q[t]]
            P[pair(b,c)] = red(pair(b,c))
            stats['lower chord'] += 1
        else:
            stats['conflict'] += 1
            return None, {Q[q[i]], Q[q[j]]}
        for M in (P,Q):
            assert sorted(v for e in M for v in e) == vertices
            assert all(h in allowed[e] for e,h in M.items())
        assert weight(Q)-weight(P) == prev_gap-1


def solve(n, R, blocks, k, profiles):
    """BFS with strict high-side closure. The grid is only for small tests."""
    high = sorted(y for y in profiles if sum(y) > k)
    if not high:
        Q = extremum(n, R, True)
        return Q if Q is not None and weight(Q) == k else None
    queue = deque([()])
    seen = set()
    while queue:
        B = queue.popleft()
        if B in seen:
            continue
        seen.add(B)
        stats['depth'] = max(stats['depth'], len(B))
        X = Matrix([[1]+[y[i] for i in B] for y in high])
        assert X.rank() == len(B)+1
        D = {}
        for i in range(len(blocks)):
            col = Matrix([y[i] for y in high])
            if X.row_join(col).rank() == X.cols:
                D[i] = X.gauss_jordan_solve(col)[0]
        for y,M in profiles.items():
            if sum(y) == k and any(y[i] != a.dot([1]+[y[j] for j in B]) for i,a in D.items()):
                stats['boundary'] += 1
                return M
        for t in product(range(n//2+1), repeat=len(B)):
            vals = {i:a.dot([1,*t]) for i,a in D.items()}
            if any(v < 0 or not v.is_integer for v in vals.values()) or sum(vals.values()) > k:
                continue
            quotas = {i:int(v) for i,v in vals.items()}
            m,A,slots = expand(n,R,blocks,B,quotas)
            P = extremum(m,A,False)
            target = k-len(slots)
            if P is None or weight(P) > target:
                continue
            Q = extremum(m,A,True)
            if weight(Q) < target:
                continue
            if set(D).intersection(P.values()):
                stats['low extra'] += 1
            M, bad = interpolate(P, Q, target, A, set(D))
            if M is not None:
                return lift(M,slots)
            assert bad.isdisjoint(D)
            for i in sorted(bad):
                queue.append(tuple(sorted((*B,i))))
            break
        else:
            return None
    raise AssertionError('unresolved')


def test():
    rng = Random(53102)

    def check(n, blue, blocks):
        R = roles(n,blue,blocks)
        profiles = {}
        for P in all_matchings(set(range(n)),R):
            hist = Counter(P.values())
            profiles[tuple(hist[i] for i in range(len(blocks)))] = P
        for k in range(n//2+1):
            M = solve(n,R,blocks,k,profiles)
            assert (M is not None) == any(sum(y) == k for y in profiles)
            if M is not None:
                assert sorted(v for e in M for v in e) == list(range(n))
                assert all(h in R[e] for e,h in M.items()) and weight(M) == k
            stats['targets'] += 1

    E = list(combinations(range(4),2))
    for states in product(range(3),repeat=len(E)):
        check(4, [e for e,s in zip(E,states) if s == 1],
              [({x},{y}) for (x,y),s in zip(E,states) if s == 2])
    for _ in range(135):
        n = rng.choice([6,8,10])
        V = list(range(n))
        blue = [e for e in combinations(V,2) if rng.random() < 0.27]
        blocks = []
        for j in range(rng.randint(2,7)):
            L = set(rng.sample(V,rng.randint(1,3)))
            U = L if j%4 == 0 else set(rng.sample(V,rng.randint(1,3)))
            blocks.append((L,U))
        check(n,blue,blocks)
    # Two independent two-unit switches force a nontrivial closure branch.
    check(8, [(0,1),(2,3),(4,5),(6,7)],
          [({x},{x+2}) for x in [0,1,4,5]])
    # The single red edge of the low side is absent above the target.
    # The high side has two labels per red edge, so none is forced there.
    check(8, [(1,2),(3,4),(5,6)],
          [({x},{x+1}) for x in [0,2,4,6] for _ in range(2)] + [({0},{7})])
    # Sparse family in the note, at small order.
    m = 6
    blue = [(i,m+(i+j)%m) for i in range(m) for j in (1,2)]
    blue += [e for e in combinations(range(m,2*m),2) if e != (m,m+1)]
    A = set(range(m))
    check(2*m, blue, [(A,A), ({m},{0,m+1})] +
          [({i},{i+m}) for i in range(1,m)])
    assert all(stats[key] for key in ['low extra','mixed','lower chord',
                                      'upper chord','conflict','boundary'])
    print(dict(stats))


if __name__ == '__main__':
    test()
