"""Layered rank with vertex-disjoint incidence cycles.
Python 3.10+, NetworkX, SymPy, onebalance.py, slotforest.py, slotpivot.py.
Each non-private cell has a single variable. Row and column IDs are integers.
"""
from collections import Counter
from functools import lru_cache
from random import Random
import networkx as nx
from onebalance import allowed, match, parity
from slotforest import intersection


def partitions(F):
    # F maps variables to cells of one supported factor.
    for side in (0,1):
        for v in {cell[side] for cell in F.values()}:
            yield {x for x,cell in F.items() if cell[side]==v}


def respects(F,G):
    # Does every matching of F satisfy all incidence equations of G?
    B = nx.Graph()
    for x,(r,c) in F.items():
        B.add_edge((0,r),(1,c),name=x)
    for group in partitions(G):
        for sign in (-1,1):
            for _,_,data in B.edges(data=True):
                data['weight'] = sign*int(data['name'] in group)
            M = nx.max_weight_matching(B,maxcardinality=True)
            if sum(B[u][v]['name'] in group for u,v in M)!=1:
                return False
    return True


def terms_cancel(first,second):
    (F,M),(G,N) = first,second
    # Compare one reference permutation, transporting matches per factor.
    transported = {}
    pending = G.copy()
    for f in F:
        for i,g in enumerate(pending):
            if f.keys()==g.keys() and respects(f,g) and respects(g,f):
                pending.pop(i)
                for x,(r,c) in f.items():
                    if M[r]==c:
                        s,t = g[x]
                        transported[s] = t
                break
        else:
            return False
    if pending:
        return False
    assert set(transported)==set(N) and set(transported.values())==set(N.values())
    return parity([M[r] for r in sorted(M)]) != parity([transported[r] for r in sorted(N)])


def square(R,C,layer,cells):
    if len(R)!=len(C):
        return False
    H = nx.Graph()
    E = {(r,c) for r,c in cells if r in R and c in C}
    reference = match(R,C,E)
    if reference is None:
        return False
    E = set().union(*allowed(reference,E))
    for r,c in E:
        H.add_edge((0,layer[r]),(1,c))
    if any((1,c) not in H for c in C):
        return False
    for component in nx.connected_components(H):
        A = {r for r in R if (0,layer[r]) in component}
        B = {c for c in C if (1,c) in component}
        cycles = nx.cycle_basis(H.subgraph(component))
        if len(cycles)>1:
            raise ValueError('layer incidence promise violated')
        choices = [None]
        if cycles:
            u,v = cycles[0][:2]
            if u[0]:
                u,v = v,u
            choices = [True,False]
        products = []
        for take in choices:
            D = {(r,c) for r,c in E if r in A and
                 (take is None or c!=v[1] or (layer[r]==u[1])==take)}
            M = match(A,B,D)
            if M is None:
                continue
            blocks = allowed(M,D)
            factors = [{cells[r,c]:(r,c) for r,c in block} for block in blocks]
            assert all(len(f)==len(b) for f,b in zip(factors,blocks))
            products.append((factors,M))
        if not products or (len(products)==2 and terms_cancel(*products)):
            return False
    return True


def rank(layer,columns,cells,private=()):
    """layer maps each row to a layer. private lists extra independent cells."""
    assert len({(layer[r],x) for (r,c),x in cells.items()})==len(cells)
    tokens = {(c,False,c) for c in columns} | {(c,True,r) for r,c in private}

    @lru_cache(None)
    def full(R,C):
        I,J = set(),set()
        for j in sorted(C):
            for i in sorted(R-I):
                if square(I|{i},J|{j},layer,cells):
                    I,J = I|{i},J|{j}
                    break
            else:
                return False
        return True

    def independent(X):
        U = frozenset(i for _,unit,i in X if unit)
        C = frozenset(i for _,unit,i in X if not unit)
        return len(U)+len(C)==len(X) and full(frozenset(layer)-U,C)
    return intersection(tokens,independent)


def direct(layer,cells,private):
    states = {(0,()):1}
    for r in sorted(layer):
        row = [(j,x) for (i,j),x in cells.items() if i==r]
        row += [(j,-1-k) for k,(i,j) in enumerate(private) if i==r]
        nxt = Counter()
        for (mask,mon),val in states.items():
            for j,x in row:
                if not mask & (1<<j):
                    nxt[mask|(1<<j),tuple(sorted(mon+(x,)))] += val*(-1)**((mask>>j).bit_count())
        if any(nxt.values()):
            states = {k:v for k,v in nxt.items() if v}
    return next(iter(states))[0].bit_count()


if __name__=='__main__':
    layer = {0:0,1:0,2:1,3:1}
    rect = {(0,0):0,(0,1):1,(1,1):2,(1,2):3,
            (2,2):1,(2,3):0,(3,0):2,(3,3):3}
    assert rank(layer,range(4),rect)==direct(layer,rect,[])==3
    pair = rect | {(i+4,j+4):x for (i,j),x in rect.items()} | {(0,4):4}
    both = {i:i//2 for i in range(8)}
    assert rank(both,range(8),pair)==direct(both,pair,[])==7
    # In a ring each row is a separate layer. Equal products can add or cancel.
    for n in range(3,9):
        L = {i:i for i in range(n)}
        D = {(i,i):i for i in L} | {(i,(i+1)%n):(i+1)%n for i in L}
        assert rank(L,range(n),D)==direct(L,D,[])==n-int(n%2==0)
    rng = Random(153)
    for test in range(1000):
        n = rng.randint(2,6)
        k = rng.randint(2,n)
        L = {i:i%k for i in range(n)}
        C = range(n)
        D = {}
        for h in range(k):
            pairs = [(i,j) for i in L if L[i]==h for j in C
                     if (j==h or j==(h+1)%k or (j>=k and j%k==h)) and rng.randrange(4)]
            labels = list(range(len(pairs)))
            rng.shuffle(labels)
            D.update(zip(pairs,labels))
        private = [(i,j) for i in L for j in C if rng.randrange(12)==0]
        assert rank(L,C,D,private)==direct(L,D,private),(L,D,private)
    print('rectangle, six rings, 1000 random signed checks passed')
