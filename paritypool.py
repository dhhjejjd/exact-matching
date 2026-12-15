"""Binary linear matroid parity for flat stars. See paritypool.md.

Python 3.10+, NetworkX. Site format as in tokenstar.py. A compiler
for fixed pools, plus a small exhaustive verification driver. Integers
are bit vectors. The exhaustive solver is NOT the polynomial parity
algorithm cited in the note.
"""
from itertools import combinations, product
from random import Random
import networkx as nx

from tokenstar import local, pm
from sparebox import cut_lists, profiles
from foldspan import good


def signatures(site):
    """sig[(a,b)] is a set of negatives, for every positive pair."""
    U,V,B,_ = site
    return {(a,b):frozenset(v for v in V if pm((U-{a,b}) | (V-{v}),
            [(i,j) for i,j in B if i in U-{a,b} and j!=v]) is not None)
            for a,b in combinations(sorted(U),2)}


def compatible(sig,e,f):
    def different(v,a,b):
        return a!=b and v in sig[tuple(sorted((a,b)))]
    a,b = e
    c,d = f
    return all((not different(v,a,c) and not different(v,b,d)) or
               (not different(v,a,d) and not different(v,b,c))
               for v in sig[tuple(sorted(e))] & sig[tuple(sorted(f))])


def labels(site,E):
    sig = signatures(site)
    assert len(set().union(*map(set,E)))==2*len(E)
    assert all(e in site[3] for e in E)
    if not all(compatible(sig,e,f) for e,f in combinations(E,2)):
        raise ValueError("incompatible red edges")
    return {v:sum(1<<j for j,e in enumerate(E) if v in sig[tuple(sorted(e))])
            for v in site[1]}


def representatives(site,T,r):
    """An endpoint family retaining every feasible set of ordinary exits."""
    U,V,B,R = site
    u0 = min(U)
    mate = local(site,set(),{u0})
    D = nx.DiGraph()
    D.add_nodes_from(U | T)
    D.add_edges_from((a,mate[v]) for a,v in B if a in U | T and a!=mate[v])
    k = len(T)+1
    sig = cut_lists(D,T | {u0},U,k)
    seen = set()
    for table in profiles(sig,k):
        colors = {}
        for e in sorted(R):
            colors.setdefault(tuple(table[u] for u in e),e)
        for P in combinations(colors,r):
            if good([x for pair in P for x in pair]):
                E = tuple(colors[p] for p in P)
                if E not in seen:
                    seen.add(E)
                    yield E


def affine(cols, rhs):
    """One solution plus its translates by single nullspace generators."""
    base = {}
    ker = []
    for unit,z in cols:
        while z:
            j = z.bit_length()
            if j not in base:
                base[j] = (unit,z)
                break
            v,w = base[j]
            unit ^= v
            z ^= w
        if not z:
            ker.append(unit)
    x = 0
    while rhs:
        j = rhs.bit_length()
        if j not in base:
            return []
        v,w = base[j]
        x ^= v
        rhs ^= w
    return [x]+[x^d for d in ker]


class Compiler:
    def __init__(self):
        self.n = 0
        self.units = {}
        self.pairs = []

    def fresh(self):
        self.n += 1
        return 1<<(self.n-1)

    def slot(self,u):
        if u not in self.units:
            self.units[u] = self.fresh()
        return self.units[u]

    def ordinary(self,vertices,edges):
        for u in vertices:
            self.slot(u)
        for a,b in edges:
            self.pairs.append((self.slot(a),self.slot(b),('edge',a,b)))

    def pool(self,T,sites,plans,g):
        """g[a] is the r-bit label guessed for hub a. Discard if False."""
        r = len(plans[0])
        assert len(sites)==len(plans) and all(len(E)==r for E in plans)
        duty = [self.fresh() for j in range(r)]
        G = self.fresh()
        for j in range(1,r):
            self.fresh()
        hub = {a:G*g[a] for a in T}
        moves = {a:[] for a in T}
        for site,E in zip(sites,plans):
            U,V,B,R = site
            lam = labels(site,E)
            coord = {v:self.fresh() for v in V}
            right = {u:0 for u in U}
            for j,(p,q) in enumerate(E):
                right[p] = right[q] = 1<<j
                self.pairs.append((self.slot(p),duty[j],('red',p,q)))
            for u in sorted(U):
                L = affine([(coord[v],lam[v]) for v in sorted(V) if (u,v) in B],
                           right[u])
                if not L:
                    return False
                for z in L:
                    self.pairs.append((self.slot(u),z,('column',u)))
            for a in T:
                opts = [coord[v] for v in sorted(V) if (a,v) in B and lam[v]==g[a]]
                if not opts:
                    return False
                hub[a] ^= opts[0]
                moves[a].extend(opts[0]^w for w in opts[1:])
        for a in T:
            for d in [0]+moves[a]:
                self.pairs.append((self.slot(a),hub[a]^d,('column',a)))
        return True

    def small_basis(self):
        """Branch on mandatory unit coordinates and prune dependent pairs."""
        if self.n%2:
            return None
        def add(A,x):
            while x:
                j = x.bit_length()
                if j not in A:
                    A[j] = x
                    return True
                x ^= A[j]
            return False

        def visit(A,L):
            if len(A)==self.n:
                return []
            options = {}
            for i,(u,v,tag) in enumerate(L):
                if u.bit_length() not in A:
                    options.setdefault(u,[]).append(i)
            if not options:
                return None
            # Every first element is a slot unit. Other vectors supported
            # on slots are units too. Include both incidences of such slots.
            for i,(u,v,tag) in enumerate(L):
                if v in options:
                    options[v].append(i)
            for i in min(options.values(),key=len):
                u,v,tag = L[i]
                B = A.copy()
                if add(B,u) and add(B,v):
                    ans = visit(B,L[:i]+L[i+1:])
                    if ans is not None:
                        return [tag]+ans
            return None
        return visit({},self.pairs)


def recover(T,sites,tags):
    M = [(a,b) for kind,a,b in (x for x in tags if x[0]!='column')]
    covered = {v for e in M for v in e}
    V = set().union(*(s[1] for s in sites))
    U = set().union(*(s[0] for s in sites))
    left = (U-covered) | T
    N = pm(left | V,[(u,v) for _,_,B,_ in sites for u,v in B if u in left])
    assert N is not None
    return M+[(u,N[u]) for u in left]


def direct(T,sites,X,r):
    """Whole original star with exits X fixed. The count follows by size."""
    n = len(sites)
    assert len(X)==n+len(T)-2*r
    vertices = T | set().union(*(s[0] | s[1] for s in sites))
    edges = [e for _,_,B,R in sites for e in B | R if not set(e)&X]
    return pm(vertices-X,edges) is not None


def branch(T,sites,plans,g,X):
    C = Compiler()
    if not C.pool(T,sites,plans,g):
        return False
    W = set(range(1000,1000+len(X)))
    C.ordinary(W,zip(sorted(W),sorted(X)))
    tags = C.small_basis()
    if tags is None:
        return False
    M = recover(T,sites,tags)
    vertices = W | T | set().union(*(s[0] | s[1] for s in sites))
    assert len(M)*2==len(vertices) and set().union(*map(set,M))==vertices
    assert len([t for t in tags if t[0]=='red'])==len(plans[0])
    assert direct(T,sites,X,len(plans[0]))
    return True


def path(T,k,d,E):
    U,V = set(range(k,k+d+1)),set(range(k+d+1,k+2*d+1))
    B = {(u,k+d+1+j) for j in range(d) for u in (k+j,k+j+1)}
    B.update((a,k+d+1+a) for a in T)
    return (U,V,B,{(k+a,k+b) for a,b in E})


def prune(site,T,E,X):
    U,V,B,_ = site
    M = local((U,V,B,set(E)),T,X,set())
    assert M is not None
    B = set(B)
    for u,v in sorted(B):
        if u in U and M[v]!=u:
            B.remove((u,v))
            if any(local((U,V,B,set()),set(),{w}) is None for w in U):
                B.add((u,v))
    assert all(sum((u,v) in B for u in U)==2 for v in V)
    return U,V,B,set(E)


def test_pruning():
    T = set(range(5))
    E = [(10,11),(12,13)]
    U,V,B,R = path(T,10,7,[(0,1),(2,3)])
    B.update(product(U,V))
    site = (U,V,B,R)
    sig = signatures(site)
    assert all(sig[e]==V for e in E)
    assert not compatible(sig,*E)
    assert not affine([(1<<v,3) for v in V],1)
    # Two classes of twins outside E, canonical ports 14 and 15.
    canon = {u:u if u<14 else 14+(u%2) for u in U}
    S = prune(site,T,E,{14,15})
    L = labels(S,E)
    g = {a:L[18+a] for a in T}
    C = Compiler()
    assert C.pool(T,[S],[E],g)
    C.ordinary({100,101},[(100,canon[16]),(101,canon[17])])
    tags = C.small_basis()
    assert tags is not None
    M = recover(T,[S],tags)
    swap = {14:16,16:14,15:17,17:15}
    lifted = [(swap.get(u,u),swap.get(v,v)) for u,v in M]
    assert all(e in B | R | {(100,16),(101,17)} for e in lifted)
    assert len(lifted)*2==len(set().union(*map(set,lifted)))==22
    print("incompatible signatures, pruning and twin lift OK")


def test_paths():
    # Run all exterior choices. In these pools the hub labels are forced.
    count = yes = diagonal = 0
    for t,r,m in [(3,1,3),(5,2,2)]:
        T = set(range(t))
        E = [(t-1,t)] if r==1 else [(0,3),(1,4)]
        S = [path(T,10+20*i,t,E) for i in range(m)]
        plans = [sorted(s[3]) for s in S]
        L = labels(S[0],plans[0])
        g = {a:L[10+t+1+a] for a in T}
        for X0 in combinations(sorted(set().union(*(s[0] for s in S))),m+t-2*r):
            X = set(X0)
            ok = branch(T,S,plans,g,X)
            count += 1
            yes += ok
            for i,(U,V,B,R) in enumerate(S):
                if X & U == U-set().union(*map(set,R)) and all(
                   len(X & s[0])==1 for j,s in enumerate(S) if i!=j):
                    assert ok
                    diagonal += 1
        if t==3:
            assert not branch(T,S,plans,g,{30,31,50,51})
        else:
            # Force distinct payers. The red paths overlap at two negatives.
            C = Compiler()
            assert C.pool(T,S,plans,g)
            C.pairs = [p for p in C.pairs if p[2][0]!='red' or p[2][1] in (10,31)]
            C.ordinary({100,101,102},[(100,11),(101,12),(102,15)])
            tags = C.small_basis()
            assert tags is not None
            M = recover(T,S,tags)
            assert (10,13) in M and (31,34) in M
            assert len(M)*2==len(set().union(*map(set,M)))==30
    print("path tests, accepted, diagonal:",count,yes,diagonal)


def test_dense():
    rng = Random(32519)
    checks = 0
    for rep in range(30):
        T = set(range(3))
        S = []
        for k in (10,30):
            U,V,B,R = path(T,k,4,[(2,3)])
            B.update(e for e in product(U | T,V) if rng.random()<0.35)
            R.update(e for e in combinations(sorted(U),2) if rng.random()<0.4)
            S.append((U,V,B,R))
        U,V,B,R = S[0]
        plans = list(representatives(S[0],T,1))
        for x in combinations(sorted(U),2):
            X = set(x)
            if local(S[0],T,X,set()) is None:
                continue
            possible = [E for E in plans if local((U,V,B,set(E)),T,X,set()) is not None]
            assert possible
            # Duplicate the first site so all local label signatures recur.
            E = possible[0]
            s2 = ({u+20 for u in U},{v+20 for v in V},
                  {(u+20 if u in U else u,v+20) for u,v in B},
                  {(a+20,b+20) for a,b in R})
            P = [E,[(a+20,b+20) for a,b in E]]
            X.add(30+rng.randrange(5))
            assert any(branch(T,[S[0],s2],P,dict(enumerate(g)),X)
                       for g in product(range(2),repeat=3))
            checks += 1
        X = set(rng.sample(sorted(U | S[1][0]),3))
        for g in product(range(2),repeat=3):
            branch(T,S,[[min(s[3])] for s in S],dict(enumerate(g)),X)
    print("dense feasible diagonal exit tests:",checks)


if __name__=='__main__':
    test_pruning()
    test_paths()
    test_dense()

