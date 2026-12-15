"""Cost-bounded avoidance of a single group sum. Python, NetworkX 3.x.
Uses double.py. Simple graphs, edge tuples (u,v,cost,label), labels mod m.
"""
from collections import Counter
from random import Random
import networkx as nx
from double import best, Obstruction, simple_parts, all_pm

UNKNOWN = object()


def minimum(n,E):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i,(u,v,c,_) in enumerate(E):
        G.add_edge(u,v,weight=c,index=i)
    M = {G[u][v]['index'] for u,v in nx.min_weight_matching(G)}
    return M if 2*len(M)==n else None


def relaxation(n,E,m,b,B):
    """Return answer (possibly None), or a list of odd-part indices."""
    M = minimum(n,E)
    cost = lambda P:sum(E[i][2] for i in P)
    if M is None or cost(M)>B:
        return None,[]
    if sum(E[i][3] for i in M)%m!=b:
        return M,[]
    try:
        candidates = best(n,E,m)
    except Obstruction as ex:
        if ex.args[0]=='odd component':
            counts = ex.args[2]
        else:
            # Recreate double.best's arcs in exactly the same order.
            fixed = {v:i for i in M for v in E[i][:2]}
            arcs = []
            for i,(u,v,c,z) in enumerate(E):
                if i in M:
                    continue
                for a,h in ((u,v),(v,u)):
                    j = fixed[h]
                    x,y,d,r = E[j]
                    arcs.append((a,x+y-h,c-d,(z-r)%m,i,j))
            C = next(p for p in simple_parts(ex.args[1],arcs)
                     if sum(arcs[a][2] for a in p)<0)
            counts = Counter({i:2 for i in M})
            for a in C:
                i,j = arcs[a][4:]
                counts[i] += 1
                counts[j] -= 1
        if sum(E[i][2]*v for i,v in counts.items())>cost(M)+B:
            return None,[]
        F = nx.MultiGraph()
        for i,v in counts.items():
            for _ in range(v):
                F.add_edge(*E[i][:2],index=i)
        assert len(F)==n and all(d==2 for _,d in F.degree())
        odd = [e['index'] for V in nx.connected_components(F) if len(V)%2
               for _,_,e in F.subgraph(V).edges(data=True)]
        assert odd
        return None,odd
    return next((Y for Y in candidates
                 if cost(Y)<=B and sum(E[i][3] for i in Y)%m!=b),None),[]


def avoid(n,E,m,b,B,stats=None):
    """Original edge IDs returned, None for no affordable answer."""
    assert len({tuple(sorted((u,v))) for u,v,_,_ in E})==len(E)
    stats = stats if stats is not None else Counter()
    cost = lambda P:sum(E[i][2] for i in P)

    def residual(yes,no):
        vertices = [v for i in yes for v in E[i][:2]]
        if yes&no or len(set(vertices))!=len(vertices):
            return None
        pos = {v:j for j,v in enumerate(sorted(set(range(n))-set(vertices)))}
        ids = [i for i,(u,v,c,z) in enumerate(E) if i not in no and u in pos and v in pos]
        data = [(pos[u],pos[v],c,z) for i in ids for u,v,c,z in [E[i]]]
        return len(pos),ids,data

    def feasible(yes,no):
        obj = residual(yes,no)
        if obj is None:
            return False
        h,ids,data = obj
        T = minimum(h,data)
        return T is not None and cost(yes)+cost(ids[i] for i in T)<=B

    def search(yes,no,depth):
        stats['nodes'] += 1
        if not feasible(yes,no):
            return None
        h,ids,data = residual(yes,no)
        Y,odd = relaxation(h,data,m,(b-sum(E[i][3] for i in yes))%m,B-cost(yes))
        if not odd:
            return None if Y is None else yes|{ids[i] for i in Y}
        # Only need to prune fixed bits encountered in the odd part.
        edges = [ids[j] for j in odd]
        for i in edges:
            if not feasible(yes|{i},no):
                return search(yes,no|{i},depth)
            if not feasible(yes,no|{i}):
                return search(yes|{i},no,depth)
        if not depth:
            return UNKNOWN
        reps = []
        for i in edges:
            for j in reps:
                if (not feasible(yes|{i},no|{j}) and not feasible(yes|{j},no|{i})) or (
                    not feasible(yes|{i,j},no) and not feasible(yes,no|{i,j})):
                    break
            else:
                reps.append(i)
        stats['max_classes'] = max(stats['max_classes'],len(reps))
        for i in reps:
            a = search(yes|{i},no,depth-1)
            if a is UNKNOWN:
                continue
            d = search(yes,no|{i},depth-1)
            if d is not UNKNOWN:
                return min((Y for Y in (a,d) if Y is not None),key=cost,default=None)
        return UNKNOWN

    for depth in range(len(E)+1):
        ans = search(set(),set(),depth)
        if ans is not UNKNOWN:
            stats['depth'] = depth
            return ans
    raise AssertionError('depth exhausted')


def affine_basis(n,E,B):
    """Return affordable matching IDs forming an affine basis, ignoring labels."""
    from math import lcm
    from sympy import Matrix, zeros
    M = minimum(n,E)
    if M is None or sum(E[i][2] for i in M)>B:
        return []
    out = [M]
    D = zeros(0,len(E))
    while True:
        for v in D.nullspace():
            scale = lcm(*(int(a.q) for a in v))
            z = [int(a*scale) for a in v]
            modulus = 1+2*sum(map(abs,z))
            F = [(u,w,c,a) for (u,w,c,_),a in zip(E,z)]
            Y = avoid(n,F,modulus,sum(z[i] for i in M),B)
            if Y is not None:
                out.append(Y)
                D = D.col_join(Matrix([[int(i in Y)-int(i in M) for i in range(len(E))]]))
                break
        else:
            return out


if __name__=='__main__':
    rng = Random(804)
    hist = Counter()
    def check(n,E,m,b,B):
        stats = Counter()
        Y = avoid(n,E,m,b,B,stats)
        hist[stats['depth']] += 1
        valid = [M for M in all_pm(set(range(n)),E)
                 if sum(E[i][3] for i in M)%m!=b and sum(E[i][2] for i in M)<=B]
        if not valid:
            assert Y is None
        else:
            cost = lambda P:sum(E[i][2] for i in P)
            assert Y in valid and cost(Y)==min(map(cost,valid))
        return stats

    # The prism with two expensive rungs, once with a negative return.
    for sign in (1,-1):
        E = [(0,1,0,0),(1,2,0,0),(2,0,sign,1),(3,4,0,0),(4,5,0,0),
             (5,3,0,0),(0,3,7,0),(1,4,7,0),(2,5,0,0)]
        for B in (0,6,7,15):
            check(6,E,2,0,B)
        if sign==1:
            for copies in (2,3):
                F = [(u+6*j,v+6*j,c,z) for j in range(copies) for u,v,c,z in E]
                check(6*copies,F,2,0,15)
    for _ in range(220):
        n = rng.choice([4,6,8,10])
        m = rng.choice([2,3,7,19])
        E = [(i,j,rng.randrange(-4,8),rng.randrange(m)) for i in range(n)
             for j in range(i+1,n) if rng.randrange(3)]
        check(n,E,m,rng.randrange(m),rng.randrange(-4,15))
    assert hist[1]
    from sympy import Matrix
    for _ in range(20):
        n = 6
        E = [(i,j,rng.randrange(2),0) for i in range(n) for j in range(i+1,n)
             if rng.randrange(4)]
        B = rng.randrange(4)
        all_sets = [M for M in all_pm(set(range(n)),E) if sum(E[i][2] for i in M)<=B]
        def rows(family):
            return Matrix([[1]+[int(i in M) for i in range(len(E))] for M in family])
        basis = affine_basis(n,E,B)
        assert all(M in all_sets for M in basis)
        assert len(basis)==rows(basis).rank()==rows(all_sets).rank()
    print('20 affine-span comparisons passed')
    print('exact comparisons by search depth',dict(hist))
