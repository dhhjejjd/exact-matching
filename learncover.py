"""Learning an affine-rank conflict cover. NetworkX 3.x, SymPy.
The optimizer uses simple graphs and cyclic labels as in turnrank.py.
"""
from collections import Counter
from itertools import combinations
from random import Random

from sympy import Matrix, zeros
from oddhit import minimum
from double import all_pm
from turnrank import avoid as driver, rings


def differences(sample,X):
    if len(sample)==1 or not X:
        return zeros(len(sample)-1,len(X))
    return Matrix([[int(i in P)-int(i in sample[0]) for i in X]
                   for P in sample[1:]])


def cover(sample,pairs):
    """Return a minimum sample-rank cover, with its rank."""
    U = sorted({i for p in pairs for i in p})
    D = differences(sample,U)
    col = {i:D[:,j] for j,i in enumerate(U)}

    def search(A,r):
        X = {i for i in U if A.row_join(col[i]).rank()==A.cols}
        edge = next((p for p in pairs if X.isdisjoint(p)),None)
        if edge is None:
            return sorted(X)
        if r:
            for i in edge:
                Y = search(A.row_join(col[i]),r-1)
                if Y is not None:
                    return Y
        return None

    for r in range(len(sample)):
        X = search(zeros(D.rows,0),r)
        if X is not None:
            return X,r
    raise AssertionError('no cover')


def patterns(n,E,B,X):
    """Nonempty leaves on all of X, including a witnessing matching."""
    def witness(yes,no):
        V = {v for i in yes for v in E[i][:2]}
        if len(V)!=2*len(yes):
            return None
        ids = [i for i,(u,v,c,z) in enumerate(E)
               if i not in no and u not in V and v not in V]
        pos = {v:j for j,v in enumerate(sorted(set(range(n))-V))}
        G = [(pos[u],pos[v],c,z) for i in ids for u,v,c,z in [E[i]]]
        T = minimum(len(pos),G)
        if T is not None:
            P = yes|{ids[i] for i in T}
            if sum(E[i][2] for i in P)<=B:
                return P
        return None

    stack = [(set(),set())]
    while stack:
        yes,no = stack.pop()
        P = witness(yes,no)
        if P is None:
            continue
        h = len(yes)+len(no)
        if h==len(X):
            yield yes,no,P
        else:
            stack.extend([(yes|{X[h]},no),(yes,no|{X[h]})])


def avoid(n,E,m,b,B,stats=None,*,endpoints=False):
    """endpoints=True uses both ends of all learned conflicts, no ranks."""
    stats = Counter() if stats is None else stats
    cost = lambda P:sum(E[i][2] for i in P)

    def learn(M,cell):
        pairs = []
        sample = [M]
        while True:
            if endpoints:
                X = sorted({i for p in pairs for i in p})
            else:
                X,r = cover(sample,pairs)
                stats['rank'] = max(stats['rank'],r)
            best = None
            for yes,no,P in patterns(n,E,B,X):
                stats['leaves'] += 1
                if not endpoints and differences(sample+[P],X).rank()>r:
                    sample.append(P)
                    stats['witnesses'] += 1
                    break
                val = cell(yes,no)
                if isinstance(val,tuple):
                    assert val not in pairs and set(val).isdisjoint(X)
                    pairs.append(val)
                    stats['conflicts'] += 1
                    break
                if val is not None and (best is None or cost(val)<cost(best)):
                    best = val
            else:
                return best

    return driver(n,E,m,b,B,stats,coordinator=learn)


def local_cases():
    # 0-4 top, 5-9 bottom, 10=x and 11=y.
    E = [(a+k,a+(k+1)%5,int(a==k==0),int(a==k==0))
         for a in (0,5) for k in range(5)]
    E += [(0,5,0,0),(10,1,1,1),(10,4,0,0),(11,6,1,1),(11,9,1,1)]
    return E


def check_family():
    E = local_cases()
    Q = list(all_pm(set(range(10)),E))
    A = list(all_pm(set(range(12)),E))
    assert Q==[{1,3,6,8,10}] and len(A)==4
    assert all(sum(E[i][2] for i in P)==2 for P in A)
    assert set.union(*Q,*A)==set(range(len(E)))
    mate = {u:v for i in Q[0] for u,v in (E[i][:2],E[i][:2][::-1])}
    states = [2,4,5,7,9,0]
    tour = [2,4,5,7,9,0]
    assert sum(E[i][2] for i in tour)==1
    for i,u,v in zip(tour,states,states[1:]+states[:1]):
        assert set(E[i][:2])=={u,mate[v]}
    for i,j in zip(tour,tour[1:]+tour[:1]):
        assert any({tour[0],i,j}<=P for P in A)
    assert all(any((i in P) for P in A) for i in (0,4))
    # The tour forces both opposite edges on each pentagon. The
    # proposed rank-two cover even covers all local incident pairs.
    X = [0,12,5,14]
    rest = set(range(len(E)))-Q[0]-set(X)
    assert all(set(E[i][:2]).isdisjoint(E[j][:2]) for i,j in combinations(rest,2))
    assert differences(Q+A,X).rank()==2
    assert len({frozenset(P.intersection(X)) for P in Q+A})==4
    assert len({frozenset(P.intersection([0,4,5,9])) for P in Q+A})==5
    assert cover(Q+A,[(0,4),(5,9)])[1]==2

    # Compare the actual two drivers on small bouquets without the pool.
    for t in (1,2,3):
        F = [(10*t,10*t+1,0,0)]
        for j in range(t):
            def pos(v):return v+10*(j if v<10 else t-1)
            F.extend((pos(u),pos(v),c,z) for u,v,c,z in E)
        n = 10*t+2
        assert len(list(all_pm(set(range(n)),F)))==1+4*t
        old,new = Counter(),Counter()
        assert driver(n,F,2,0,6,old) is None
        assert avoid(n,F,2,0,6,new,endpoints=True) is None
        assert old['depth']==t and new['conflicts']==t
        print('blocks',t,'old depth',old['depth'],'old/new cells',old['nodes'],new['nodes'])

    # Direct enumeration in the pool at small odd lengths.
    for m in (3,5):
        R = [(i,2*m+j,int(i//2!=j//2),0)
             for i in range(2*m) for j in range(2*m)
             if (i//2-j//2)%m in (0,1,m-1)]
        for omit in (set(),{0,2*m}):
            costs = {sum(R[i][2] for i in P) for P in all_pm(set(range(4*m))-omit,R)}
            assert min(c for c in costs if c%2)==m
            assert set(range(0,m,2))<=costs


def test():
    rng = Random(1323)
    for _ in range(50):
        U = list(range(rng.randrange(2,8)))
        sample = [set()]+[{i for i in U if rng.randrange(2)} for _ in range(5)]
        pairs = [p for p in combinations(U,2) if rng.randrange(2)]
        X,r = cover(sample,pairs)
        assert all(not set(p).isdisjoint(X) for p in pairs)
        assert differences(sample,X).rank()==r
        assert r==min(differences(sample,Y).rank()
                      for k in range(len(U)+1) for Y in combinations(U,k)
                      if all(not set(p).isdisjoint(Y) for p in pairs))

    totals = [Counter(),Counter()]
    def check(n,E,m,b,B):
        cost = lambda F:sum(E[i][2] for i in F)
        P = [F for F in all_pm(set(range(n)),E) if cost(F)<=B]
        valid = [F for F in P if sum(E[i][3] for i in F)%m!=b]
        for mode in (False,True):
            s = Counter()
            Y = avoid(n,E,m,b,B,s,endpoints=mode)
            assert (Y in valid and cost(Y)==min(map(cost,valid))) if valid else Y is None
            totals[int(mode)].update(s)
        X = rng.sample(range(len(E)),min(len(E),5))
        actual = {frozenset(F.intersection(X)) for F in P}
        found = list(patterns(n,E,B,X))
        assert {frozenset(A) for A,D,F in found}==actual and len(found)==len(actual)
        assert all(F in P and A<=F and not D&F for A,D,F in found)

    for sign in (-1,1):
        for t in (1,2):
            G = [(u+12*j,v+12*j,c,z) for j in range(t) for u,v,c,z in rings(sign)]
            check(12*t,G,2,0,11)
    check(16,rings(1)+[(12,13,0,0),(14,15,0,0),(12,14,1,1),(13,15,1,0)],2,0,13)
    for _ in range(100):
        n = rng.choice([4,6,8,10])
        E = [(u,v,rng.randint(-7,6),rng.randrange(23))
             for u,v in combinations(range(n),2) if rng.randrange(3)]
        m = rng.choice([2,6,23])
        M = minimum(n,E)
        b = sum(E[i][3] for i in M or [])%m
        check(n,E,m,b,rng.randint(-6,11))
    check_family()
    print('50 cover comparisons, 105 projection checks and optimization cases per mode')
    for s in totals:
        assert s['conflicts'] and s['negative']
        print(dict(s))
    assert totals[0]['witnesses'] and not totals[1]['witnesses']
    print('bouquet and pool checks passed')


if __name__=='__main__':
    test()

