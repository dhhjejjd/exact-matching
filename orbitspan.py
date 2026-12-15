"""Deterministic coefficient rank. Python 3.10+, NetworkX, beside slotpivot.py.
Integer labels 0..N-1 in layout order. The reference DP is for small frontiers.
"""
from collections import defaultdict
from itertools import combinations
from random import Random
import networkx as nx
from slotpivot import oracle, pm


def wedge(a,b):
    if a&b:
        return 0
    parity = 0
    while b:
        bit = b&-b
        parity ^= (a>>bit.bit_length()).bit_count()&1
        b ^= bit
    return 1-2*parity


def terms(entries):
    """Exterior product of 1+c e_row e_col for a single variable."""
    out = [(0,0,1)]
    for r,s,c in entries:
        for mask,k,d in out[:]:
            sign = wedge(mask,r|s)*wedge(r,s)
            if sign:
                out.append((mask|r|s,k+1,sign*d*c))
    return out


def norm(groups):
    # 'groups' contain (slot mask, degree in local edge variable, sign*value).
    # Full global masks keep the signs simple. Completed slots are mandatory.
    last = {}
    for i,group in enumerate(groups):
        for mask,_,_ in group:
            while mask:
                bit = mask&-mask
                last[bit] = i
                mask ^= bit
    due = [0]*len(groups)
    for bit,i in last.items():
        due[i] |= bit
    table = {(0,0):1}
    for group,need in zip(groups,due):
        nxt = defaultdict(int)
        cache = {}
        def options(a):
            if a not in cache:
                by = defaultdict(list)
                for m,k,c in group:
                    if (a|m)&need!=need:
                        continue
                    sign = wedge(a,m)
                    if sign:
                        by[k].append((a|m,sign*c))
                cache[a] = by
            return cache[a]
        for (a,b),val in table.items():
            left,right = options(a),options(b)
            for k in left.keys()&right.keys():
                for x,u in left[k]:
                    for y,v in right[k]:
                        nxt[x,y] += val*u*v
                        if len(nxt)>150000:
                            raise MemoryError('reference frontier limit; use a smaller layout')
        table = {k:v for k,v in nxt.items() if v}
        if not table:
            return 0
    assert len(table)==1
    result = next(iter(table.values()))
    assert result>0
    return result


def minor_norm(G,rows,cols):
    """Squared coefficient norm of the bordered determinant.
    cols contains (vertex, dyadic exponent) pairs. Omit unused layers.
    """
    assert len(rows)==len(cols)
    levels = sorted({j for y,j in cols})
    row = {}
    col = {}
    order = 0
    groups = []
    for x in range(len(G)):
        for j in levels:
            row[x,j],col[x,j] = 1<<order,1<<(order+1)
            order += 2
        if x in rows:
            groups.append([(1<<order|col[x,j],0,wedge(1<<order,col[x,j]))
                           for j in levels])
            order += 1
        for j in levels:
            if (x,j) in cols:
                groups.append([(row[x,j]|1<<order,0,wedge(row[x,j],1<<order))])
                order += 1
        for y in sorted(G[x]):
            if y>=x:
                continue
            entries = []
            for j in levels:
                c = 1<<(j*G[x][y]['red'])
                entries.extend([(row[y,j],col[x,j],c),(row[x,j],col[y,j],-c)])
            groups.append(terms(entries))
    if not levels:
        return 1
    # A full matching ensures no isolated original rows/columns.
    return norm(groups)


def extract(G,X,Y):
    if set(G)!=set(range(len(G))) or not pm(G):
        raise ValueError('number consecutively and supply a graph with a perfect matching')
    I,C = oracle(G)(X,Y)
    rows = set(I)
    cols = {(y,0) for y in C}
    cap = min(len(G)//2,1+sum(d['red'] for _,_,d in G.edges(data=True)),
              1+sum(1-d['red'] for _,_,d in G.edges(data=True)))
    for j in range(1,cap):
        if len(rows)==len(X) or not rows:
            break
        before = len(rows)
        for y in sorted(C):
            for x in sorted(set(X)-rows):
                if minor_norm(G,rows|{x},cols|{(y,j)}):
                    rows.add(x)
                    cols.add((y,j))
                    break
        if len(rows)==before:
            break
    return rows,cols


def direct(G,X,Y,U):
    """Independent symbolic coefficient rows for small inputs only."""
    from sympy import symbols, Matrix, expand
    from sympy.polys.matrices import DomainMatrix
    from functools import lru_cache
    t = symbols('t')
    E = sorted(tuple(sorted(e)) for e in G.edges)
    z = dict(zip(E,symbols('a:'+str(len(E)))))
    @lru_cache(None)
    def pf(S):
        if not S:
            return 1
        i = S[0]
        return sum((-1)**(j-1)*z[i,k]*t**G[i][k]['red']*
                   pf(S[1:j]+S[j+1:]) for j,k in enumerate(S) if j and (i,k) in z)
    def entry(x,y):
        if x==y:
            return 0
        return (1 if x<y else -1)*(-1)**(x+y)*pf(tuple(sorted(set(G)-{x,y})))
    def rank(names):
        if not names:
            return 0
        M = Matrix([[p for y in sorted(Y) for p in
                     [expand(entry(x,y)).coeff(t,k)
                      for k in range(len(G)//2)]] for x in sorted(names)])
        return DomainMatrix.from_Matrix(M).rank()
    assert rank(X)==rank(U)==len(U)


def audit():
    from ratios import recognize
    from sympy import Matrix, Poly, symbols
    # Compare the full coefficient norm with a direct bordered determinant.
    G = nx.complete_graph(4)
    for x,y in G.edges:
        G[x][y]['red'] = int((x,y)==(0,1))
    z = symbols('z:6')
    for x in range(3):
        for y in range(x+1,3):
            H = Matrix.zeros(10)
            for j in range(2):
                for v,(a,b) in zip(z,G.edges):
                    c = v*2**(j*G[a][b]['red'])
                    H[4*j+a,4*j+b],H[4*j+b,4*j+a] = c,-c
                H[4*j+3,8+j] = 1
                H[8,4*j+x] = H[9,4*j+y] = 1
            value = sum(a*a for a in Poly(H.det(method='domain-ge'),*z).coeffs())
            assert minor_norm(G,{x,y},{(3,0),(3,1)})==value
            print('border norm',x,y,value)
    G = nx.cycle_graph(4)
    G.add_edges_from([(3,4),(4,5)])
    for x,y in G.edges:
        G[x][y]['red'] = int((x,y)==(2,3))
    X,Y = {0,2,4},{5}
    assert recognize(G,X,Y)[0] is False
    U,C = extract(G,X,Y)
    assert len(U)==2
    direct(G,X,Y,U)
    print('non-diagonal square with tail',sorted(U))
    G[4][5]['red'] = 1  # raise the cap to three, forcing a plateau test
    assert extract(G,X,Y)[0]==U
    rng = Random(790)
    for i in range(60):
        n = 4+2*(i%2)
        G = nx.empty_graph(n)
        G.add_edges_from((j,j+1) for j in range(0,n,2))
        G.add_edges_from(e for e in combinations(G,2)
                         if (n==4 or e[1]-e[0]<=2) and rng.random()<.42)
        for u,v in G.edges:
            G[u][v]['red'] = rng.randrange(2)
        X = set(rng.sample(range(n),3))
        Y = set(rng.sample(range(n),1+i%3))
        U,C = extract(G,X,Y)
        direct(G,X,Y,U)
    print('60 symbolic rank checks passed')
    for n in range(2,5):
        G = nx.path_graph(2*n)
        for u,v in G.edges:
            G[u][v]['red'] = int(min(u,v)%2==0 and abs(u-v)==1)
        X,Y = set(range(0,2*n,2)),{2*n-1}
        U,C = extract(G,X,Y)
        assert U==X and len(C)==n
    print('sharp growth checks passed')


if __name__=='__main__':
    audit()

