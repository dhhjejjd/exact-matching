"""Rectangle certificates for perfect submatrices and Exact Matching.
Python 3.10+, rowcover.py and SymPy. No numerical rank tests.
"""
from collections import Counter
from itertools import combinations, product, permutations
from random import Random

from rowcover import balanced, direct, layout_solver


def subsets(X):
    for i in range(len(X)+1):
        for a in combinations(X,i):
            yield frozenset(a)


class Hall:
    """One rectangular Boolean matrix, given by row neighborhoods."""

    def __init__(self,neighbors,columns):
        self.S = frozenset(neighbors)
        self.C = frozenset(columns)
        assert all(set(N)<=self.C for N in neighbors.values())
        flats = {self.S}
        for c in self.C:
            Z = frozenset(i for i in self.S if c not in neighbors[i])
            flats |= {F&Z for F in flats}
        self.flats = sorted(flats,key=lambda F:(len(F),sorted(F)))
        self.bot = self.flats[0]
        self.perp = {F:self.C.difference(*(neighbors[i] for i in F))
                     for F in self.flats}
        self.inside = {}
        self.height = {}
        self.cache = {}
        self.h = self.interval(self.bot,self.S)[1]

    def interval(self,A,D):
        if (A,D) not in self.inside:
            chain = {}
            for F in self.flats:
                if A<=F<=D:
                    chain[F] = 1+max((v for G,v in chain.items() if G<F),default=-1)
            self.inside[A,D] = tuple(chain)
            self.height[A,D] = chain[D]
        return self.inside[A,D],self.height[A,D]

    def records(self,X,A,D):
        key = (X,A,D)
        if key in self.cache:
            return self.cache[key]
        x,y = len(X&A),len(X&D)
        interval,h = self.interval(A,D)
        if x==y or h<=1:
            ans = ((A,D,x,y,(),None),)
        else:
            # The top is already checked. Hit all heavy proper flats.
            heavy = [F for F in interval if F<D and h*(len(X&F)-x)>y-x]
            pool = sorted((X&D)-A)
            net = next(P for j in range(min(len(pool),64*h**3)+1)
                       for P in combinations(pool,j) if all(F.intersection(P) for F in heavy))
            closures = {frozenset.intersection(*(F for F in interval if u in F)) for u in net}
            children = [self.records(X,F,D) for F in interval if F in closures and F<D]
            # A proper join can be enlarged to any containing coatom.
            tops = [F for F in interval if F<D and not any(F<G<D for G in interval)]
            tail = [v for H in tops for v in self.records(X,A,H)]
            ans = tuple((A,D,x,y,kids,z) for kids in product(*children) for z in tail)
        self.cache[key] = ans
        return ans

    def keys(self,X):
        X = frozenset(X)
        if X&self.bot or len(X)>len(self.C):
            return ()
        return self.records(X,self.bot,self.S)

    def accepts(self,key,B):
        """Column-side rectangle test, used only by the finite checker."""
        def visit(a):
            A,D,x,y,kids,tail = a
            if x+len(B&self.perp[A])>len(B) or y+len(B&self.perp[D])>len(B):
                return False
            if tail is None:
                return True
            interval,h = self.interval(A,D)
            near = [F for F in interval if h*(len(B)-x-len(B&self.perp[F]))<y-x]
            first = next((H for H in interval if H<D and not any(H<G<D for G in interval)
                          and all(F<=H for F in near)),None)
            if tail[1]!=first:
                return False
            return visit(tail) and all(visit(b) for b in kids)
        return len(B)==key[3] and visit(key)


def solve(n,E,tree,stats=None):
    stats = Counter() if stats is None else stats
    def build(S):
        R = {i:set() for i in S}
        for i,j,c in E:
            if i in S and j not in S:
                R[i].add((j,c))
            if j in S and i not in S:
                R[j].add((i,c))
        H = Hall(R,{(j,c) for j in range(n) if j not in S for c in (0,1)})
        stats['height'] = max(stats['height'],H.h)
        def keys(X):
            if H.h>=3 and min(len(X),len(S)-len(X))<=H.h:
                return (X,)
            return H.keys(X)
        return keys
    return layout_solver(n,E,tree,None,1,stats,certificates=build)


def verify_matrix(R,C):
    H = Hall(R,C)
    h = 0
    count = 0
    for X in subsets(R):
        keys = H.keys(X)
        for Y in combinations(C,len(X)):
            good = 0
            for image in permutations(Y):
                if all(v in R[u] for u,v in zip(X,image)):
                    good += 1
                    if good>1:
                        break
            assert int(bool(good))==sum(H.accepts(a,set(Y)) for a in keys)
            if good==1:
                h = max(h,len(X))
            count += 1
    assert h==H.h
    return count


def test():
    rng = Random(39494)
    count = 0
    for mask in range(512):
        R = {i:{j for j in range(3) if mask>>(3*i+j)&1} for i in range(3)}
        count += verify_matrix(R,range(3))
    for _ in range(40):
        R = {i:{j for j in range(5) if rng.randrange(3)} for i in range(5)}
        count += verify_matrix(R,range(5))
    print('equal-size submatrix comparisons',count)
    stats = Counter()
    for _ in range(100):
        n = rng.choice([4,6,8,10])
        E = {(i,j,z) for i,j in combinations(range(n),2) for z in (0,1)
             if rng.randrange(3)==0}
        tree = balanced(rng.sample(range(n),n))
        ans = solve(n,E,tree,stats)
        assert set(ans)==direct(n,E)
        for c,M in ans.items():
            assert set(M)<=E and sorted(v for i,j,z in M for v in (i,j))==list(range(n))
            assert sum(z for i,j,z in M)==c
    print('100 spectrum and witness checks',dict(stats))
    assert stats['dropped']
    # Off-diagonal blowup. Different exposed row multiplicities with
    # the same total need not be distinguished for every request.
    R = {i:{j for j in range(12) if j//3!=i//3} for i in range(12)}
    H = Hall(R,range(12))
    assert H.h==2
    X = frozenset([0,1,3,4,6,7])
    Z = frozenset([0,1,3,4,5,7])
    Y = frozenset([0,1,2,6,7,9])
    assert any(H.accepts(a,Y) for a in set(H.keys(X))&set(H.keys(Z)))
    # On the checkerboard the plain (one half of rows) relation
    # has height at most four, by closure of crosses under intersection.
    for m in (4,6,8):
        V = list(range(m*m))
        R = {u:{v for v in V if u//m!=v//m and u%m!=v%m} for u in V}
        assert Hall(R,V).h==4
    print('blowup and checkerboard heights verified')
    # A constant-cardinality, constant-index-sum identity submatrix.
    sets = [I for I in combinations(range(10),5) if sum(I)==22]
    for I,J in product(sets,repeat=2):
        # In the full lower triangle, sorted pairing works iff any does.
        assert all(i>=j for i,j in zip(I,J))==(I==J)
    print('triangular obstruction size',len(sets))


if __name__=='__main__':
    test()

