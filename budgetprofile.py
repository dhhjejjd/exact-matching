"""Exact finite checks of the sparse profile algorithm (NetworkX 3, SymPy).
The integer search here uses a grid, not the paper's FPT LP/LLL routine.
Types are sets of original vertices, J contains unordered type pairs.
A record (u,v,i,j) is a red edge with its assigned types, or i=j=-1
for blue. Original vertices and type indices start at zero.
"""
from itertools import combinations, product
from random import Random

import networkx as nx
from sympy import Matrix, zeros


def pair(i,j):
    return (i,j) if i<=j else (j,i)


def profile(P,p):
    y = [0]*p
    for u,v,i,j in P:
        if i>=0:
            y[i] += 1
            y[j] += 1
    return tuple(y)


def cheapest(G,I,y,*,maximum=False):
    """Minimum (or maximum) red count at one integral prescription."""
    n,B,S,J = G
    free = [[i for i,T in enumerate(S) if v in T and i not in I] for v in range(n)]
    H = nx.Graph()
    H.add_nodes_from(range(n))
    for u,v in B:
        H.add_edge(u,v,weight=0,record=(u,v,-1,-1))
    for u,v in combinations(range(n),2):
        # Parallel red is dominated by blue only for two untracked ends.
        if H.has_edge(u,v) and not maximum:
            continue
        choice = next(((i,j) for i in free[u] for j in free[v] if pair(i,j) in J),None)
        if choice is not None:
            H.add_edge(u,v,weight=1,record=(u,v,*choice))
    slots = [(i,t) for i,d in zip(I,y) for t in range(d)]
    for i,t in slots:
        L,R = ('L',i,t),('R',i,t)
        H.add_nodes_from([L,R])
        for u in S[i]:
            H.add_edge(u,L,weight=0)
        for v in range(n):
            j = next((j for j in free[v] if pair(i,j) in J),None)
            if j is not None:
                H.add_edge(R,v,weight=1,record=(R,v,i,j))
    for (i,t),(j,s) in combinations(slots,2):
        if pair(i,j) in J:
            a,b = ('R',i,t),('R',j,s)
            H.add_edge(a,b,weight=1,record=(a,b,i,j))
    M = (nx.max_weight_matching(H,maxcardinality=True) if maximum
         else nx.min_weight_matching(H))
    if 2*len(M)!=len(H):
        return None
    mate = {u:v for a,b in M for u,v in ((a,b),(b,a))}
    def original(u):
        return u if isinstance(u,int) else mate['L',u[1],u[2]]
    P = []
    for u,v in M:
        if 'record' in H[u][v]:
            a,b,i,j = H[u][v]['record']
            P.append((original(a),original(b),i,j))
    assert sorted(v for e in P for v in e[:2])==list(range(n))
    assert all((pair(a,b) in B if i<0 else
                a in S[i] and b in S[j] and pair(i,j) in J) for a,b,i,j in P)
    assert tuple(profile(P,len(S))[i] for i in I)==tuple(y)
    return P


def system(rows,p):
    return (Matrix([[a-b for a,b in zip(y,rows[0])] for y in rows[1:]])
            if len(rows)>1 else zeros(0,p))


def solve(G,k,engine=None):
    n,_,S,_ = G
    p = len(S)
    def query(I,coeff,rhs,unequal=False):
        if engine is not None:
            return engine(G,k,I,coeff,rhs,unequal)
        for y in product(*(range(min(len(S[i]),2*k)+1) for i in I)):
            if sum(y)>2*k or (sum(a*v for a,v in zip(coeff,y))==rhs)==unequal:
                continue
            P = cheapest(G,I,y)
            if P is not None and sum(profile(P,p))<=2*k:
                return P
        return None

    P = query([],[],0)
    if P is None:
        return [],None
    base = profile(P,p)
    rows = [base]
    while True:
        D = system(rows,p)
        I = list(D.rref()[1])
        r = len(I)
        assert r==len(rows)-1
        W = D.extract(range(r),I).inv()*D if r else zeros(0,p)

        intercept = [base[j]-sum(base[i]*W[t,j] for t,i in enumerate(I))
                     for j in range(p)]

        for j in range(p):
            if j in I:
                continue
            P = query(I+[j],[-W[t,j] for t in range(r)]+[1],intercept[j],True)
            if P is not None:
                rows.append(profile(P,p))
                break
        else:
            coeff = [sum(W.row(t)) for t in range(r)]
            P = query(I,coeff,2*k-sum(intercept))
            assert P is None or sum(profile(P,p))==2*k
            return rows,P


def direct(G):
    """Enumerate assigned matchings on original vertices, without gadgets."""
    n,B,S,J = G
    def visit(U):
        if not U:
            yield []
            return
        u = min(U)
        for v in U-{u}:
            choices = [(-1,-1)] if (u,v) in B else []
            choices += [(i,j) for i,T in enumerate(S) if u in T
                         for j,W in enumerate(S) if v in W and pair(i,j) in J]
            if choices:
                for rest in visit(U-{u,v}):
                    for i,j in choices:
                        yield [(u,v,i,j)]+rest
    return list(visit(set(range(n))))


def check(G,rng):
    n,B,S,J = G
    p = len(S)
    Y = sorted({profile(P,p) for P in direct(G)})
    for k in range(n//2+1):
        rows,P = solve(G,k)
        A = [y for y in Y if sum(y)<=2*k]
        assert all(y in A for y in rows) and bool(rows)==bool(A)
        if A:
            assert len(rows)-1==system(A,p).rank()
        assert (P is not None)==any(sum(y)==2*k for y in A)
    for _ in range(5):
        I = rng.sample(range(p),rng.randrange(p+1))
        y = ([rng.randrange(len(S[i])+1) for i in I] if not Y or rng.randrange(2)
             else [0]*len(I))
        if Y and rng.randrange(2):
            q = rng.choice(Y)
            y = [q[i] for i in I]
        P = cheapest(G,I,y)
        value = min((sum(q) for q in Y if [q[i] for i in I]==y),default=None)
        assert (None if P is None else sum(profile(P,p)))==value


def chains():
    # Independent checks on the count description, not the large graph.
    for q in range(3,9):
        m = 3
        L = [q*q]*m+[q,q+1]
        a = sum(L)
        k = a+2*(q*q-q-1)
        Y = list(product(range(1,2*q+4,2),repeat=m+2))
        totals = {sum(x*t for x,t in zip(y,L)) for y in Y}
        A = [y for y in Y if sum(x*t for x,t in zip(y,L))<=k]
        assert k not in totals and {k-2,k+2}<=totals
        assert system(A,m+2).rank()==2
        assert len(A)==q*(q-1)//2


if __name__=='__main__':
    rng = Random(91871)
    count = 0
    # Explicit overlap, internal red clique and blue/red parallel options.
    check((4,{(0,1),(2,3)},[{0,1,2},{0,2,3}],{(0,0),(0,1),(1,1)}),rng)
    for _ in range(120):
        n = rng.choice([2,4,6,8])
        p = rng.randrange(5)
        S = [{v for v in range(n) if rng.randrange(3)==0} or {rng.randrange(n)}
             for i in range(p)]
        B = {e for e in combinations(range(n),2) if rng.randrange(3)==0}
        J = {(i,j) for i in range(p) for j in range(i,p) if rng.randrange(2)}
        check((n,B,S,J),rng)
        count += 1
    chains()
    print(count+1,'graphs, every target and five partial prescriptions each')
    print('chain count checks passed for q=3..8')

