"""Signed Hall flags. Run with halltree.py, rowcover.py and SymPy.
The solver takes an arbitrary binary vertex tree, no width bound required.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import prod
from random import Random

from halltree import Hall, subsets
from rowcover import balanced, direct


class Flags:
    def __init__(self, rows, cols):
        H = self.H = Hall(rows, cols)
        self.rows = rows
        self.isolated = H.perp[H.S]
        self.flags = []
        middle = [F for F in H.flats if H.bot < F < H.S]

        def extend(A, chain):
            self.flags.append(chain)
            for F in middle:
                if A < F:
                    extend(F, chain+(F,))
        extend(H.bot, ())

    def features(self, X):
        """Sparse row. Cumulative counts uniquely determine increments."""
        H = self.H
        if X & H.bot or len(X) > len(H.C)-len(self.isolated):
            return ()
        fixed = {}
        for F in H.flats:
            if H.C.difference(*(self.rows[i] for i in X & F)) == H.perp[F]:
                fixed[F] = len(X & F)
        return tuple((len(X), j, tuple(fixed[F] for F in chain))
                     for j, chain in enumerate(self.flags)
                     if all(F in fixed for F in chain))

    def column(self, key, B):
        m, j, counts = key
        if len(B) != m or B & self.isolated:
            return 0
        return (-1)**len(counts) * all(
            x+len(B & self.H.perp[F]) > m
            for x, F in zip(counts, self.flags[j]))

    def colors(self, key, vertices, k):
        """Sum an integer column coordinate over outside color assignments."""
        m, j, counts = key
        if len(vertices) != m:
            return 0
        dp = Counter({(0, (0,)*len(counts)): 1})
        for v in vertices:
            after = Counter()
            for z in (0, 1):
                slot = (v, z)
                if slot not in self.H.C or slot in self.isolated:
                    continue
                delta = tuple(slot in self.H.perp[F] for F in self.flags[j])
                for (r, b), ways in dp.items():
                    after[r+z, tuple(s+t for s,t in zip(b, delta))] += ways
            dp = after
        return (-1)**len(counts)*sum(
            w for (r,b),w in dp.items() if r == k
            and all(x+y > m for x,y in zip(counts,b)))


def reduce_rows(table, factors, stats):
    """One or two lists. Keep original matching witnesses at F2 pivots."""
    out, pivots = {}, defaultdict(dict)
    for (lists, c), matching in table.items():
        assert len(lists) == len(factors)
        row = set(product(*(D.features(X) for D,X in zip(factors,lists))))
        if not row:
            stats['zero'] += 1
            continue
        basis = pivots[c]
        while row:
            p = min(row)
            if p not in basis:
                basis[p] = row
                out[lists,c] = matching
                break
            row ^= basis[p]
        else:
            stats['dependent'] += 1
    return out


def solve(n, edges, tree, stats=None):
    """Edges (u,v,color) with u<v. Leaves are the integers 0,...,n-1."""
    stats = Counter() if stats is None else stats
    adj = {i: set() for i in range(n)}
    for u,v,z in edges:
        assert 0 <= u < v < n and z in (0,1)
        adj[u].add((v,z))
        adj[v].add((u,z))

    def visit(node):
        if isinstance(node, int):
            S = frozenset([node])
            table = {((S,),0): ()}
        else:
            A, L, left = visit(node[0])
            B, R, right = visit(node[1])
            assert not A & B
            S = A | B
            table = {}
            for ((U,),a), P in left.items():
                for ((V,),b), Q in right.items():
                    stage = {((frozenset(),V),a+b): P+Q}
                    for u in sorted(U):
                        temp = {}
                        for ((skip,free),c), M in stage.items():
                            temp[(skip | {u},free),c] = M
                            for v,z in sorted(adj[u]):
                                if v in free:
                                    e = (min(u,v),max(u,v),z)
                                    temp[(skip,free-{v}),c+z] = M+(e,)
                        stage = reduce_rows(temp, (L,R), stats)
                    for ((skip,free),c), M in stage.items():
                        table[(skip | free,),c] = M
        C = {(v,z) for v in adj if v not in S for z in (0,1)}
        D = Flags({u: adj[u] & C for u in S}, C)
        stats['height'] = max(stats['height'], D.H.h)
        return S, D, reduce_rows(table, (D,), stats)

    all_rows, _, answer = visit(tree)
    assert all_rows == frozenset(adj)
    return {c:M for ((X,),c),M in answer.items() if not X}


def brute(rows, X, B):
    return len(X) == len(B) and any(
        all(v in rows[u] for u,v in zip(X,p)) for p in permutations(B))


def test():
    rng = Random(30129)
    counts = Counter()

    def check(rows, cols):
        D = Flags(rows, cols)
        # All possible positive step sizes, even if unrealizable together.
        r = len(rows)
        bound = 1+sum(2**(i-1)*prod(range(r-i+1,r+1)) for i in range(1,D.H.h))
        dim = sum(prod(len(F-A) for A,F in zip((D.H.bot,)+ch,ch))
                  for ch in D.flags)
        assert dim <= bound
        for X in subsets(rows):
            keys = D.features(X)
            for B in subsets(cols):
                assert sum(D.column(t,B) for t in keys) == brute(rows,X,B)
                counts['entries'] += 1

    for mask in range(512):
        check({i:{j for j in range(3) if mask >> (3*i+j) & 1}
               for i in range(3)}, range(3))
    for _ in range(40):
        r,c = rng.choice([(5,5),(4,6),(6,4)])
        check({i:{j for j in range(c) if rng.randrange(2)}
               for i in range(r)}, range(c))
    for rep in range(25):
        C = set(product(range(3),range(2)))
        rows = {i:{s for s in C if not rep or rng.randrange(2)} for i in range(3)}
        D = Flags(rows,C)
        for X in subsets(rows):
            for Y in subsets(range(3)):
                if len(X) != len(Y):
                    continue
                for k in range(len(Y)+1):
                    ans = sum(D.colors(t,Y,k) for t in D.features(X))
                    assert ans == sum(brute(rows,X,{(v,int(v in red)) for v in Y})
                                      for red in combinations(Y,k))
                    if not rep and len(Y) == 2 and k == 1:
                        assert ans == 2
                    counts['colored'] += 1

    for h,s in [(2,4),(3,4),(4,2)]:
        rows = {i:{j for j in range(h*s) if i//s == j//s} for i in range(h*s)}
        D = Flags(rows, range(h*s))
        assert D.H.h == h
        sets = [frozenset(i*s+j for i,t in enumerate(a) for j in range(t))
                for a in product(range(s+1),repeat=h) if sum(a) == h*s//2]
        for X in sets:
            keys = D.features(X)
            for B in sets:
                assert sum(D.column(t,B) for t in keys) == (X == B)
                counts['central'] += 1

    stats = Counter()
    # Scaled-down local obstruction. On a type cycle with red loops,
    # the red neighborhoods of demand types 0,3,6 are disjoint.
    # Enumerate arbitrary candidates, not only the diagonal witnesses.
    demand = (0,3,6)
    rows = {i:{j for j in demand if (i-j)%9 in (0,1,8)} for i in range(9)}
    for m in (2,3):
        requests = [v for v in product(range(3),repeat=3) if sum(v)==m]
        for X in combinations(range(9),m):
            feasible = []
            for v in requests:
                B = [j for j,t in zip(demand,v) for _ in range(t)]
                if brute(rows,X,B):
                    feasible.append(v)
            assert len(feasible) <= 1
            counts['arbitrary'] += 1

    for rep in range(100):
        n = rng.randrange(2,11)
        E = {(i,j,z) for i,j in combinations(range(n),2) for z in (0,1)
             if rng.randrange(5) < 2}
        order = rng.sample(range(n),n)
        tree = balanced(order)
        if rep % 2:
            tree = order[0]
            for v in order[1:]:
                tree = tree, v
        ans = solve(n,E,tree,stats)
        assert set(ans) == direct(n,E)
        for c,M in ans.items():
            assert set(M) <= E and sum(z for _,_,z in M) == c
            assert sorted(i for u,v,_ in M for i in (u,v)) == list(range(n))
        counts['graphs'] += 1
    assert stats['dependent'] > 0
    print(counts,stats)


if __name__ == '__main__':
    test()
