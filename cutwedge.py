"""Rank and red-degree support for rational alternating matrix spaces.
Python 3.10+, SymPy. Tree leaves are variable indices, starting at 0.
"""
from itertools import combinations
from collections import defaultdict
from sympy import Matrix, zeros, eye


def basis(M):
    return M[:,list(M.rref()[1])]


def intersection(A,B):
    if not A.cols or not B.cols:
        return zeros(A.rows,0)
    kernel = A.row_join(-B).nullspace()
    return A*Matrix.hstack(*kernel)[:A.cols,:] if kernel else zeros(A.rows,0)


def left_inverse(B):
    rows = list(B.T.rref()[1])
    return B[rows,:].inv()*eye(B.rows)[rows,:]


def normal(A,W,b):
    # W spans im A, first b vectors span the boundary.
    if not W.cols:
        return W,[]
    L = left_inverse(W)
    C = L*A*L.T
    T = eye(W.cols)
    pairs = []
    unused = set(range(W.cols))
    while unused:
        i = max(unused)
        j = max(k for k in unused if C[i,k])
        u,v = C[:,j]/C[i,j],-C[:,i]
        T[:,i],T[:,j] = u,v
        C = C-u*v.T+v*u.T
        unused.difference_update((i,j))
        pairs.append((i,j))
    assert C.is_zero_matrix
    return W*T[:,:b],pairs


def plus(out,mask,x):
    a = out.get(mask,0)+x
    if a:
        out[mask] = a
    else:
        out.pop(mask,None)


def wedge(A,B):
    out = {}
    for i,x in A.items():
        for j,y in B.items():
            if i&j:
                continue
            p = sum((i>>(b+1)).bit_count() for b in range(j.bit_length()) if j>>b&1)
            plus(out,i|j,(-1)**p*x*y)
    return out


def add(table,key,v,trace):
    # Keep original slices. Echelon vectors are only independence tests.
    if not v:
        return
    pivots = table[key]
    w = v.copy()
    while w:
        j = min(w)
        if j not in pivots:
            from sympy import S
            a = S(w[j])
            pivots[j] = v,{i:x/a for i,x in w.items()},trace
            return
        a = w[j]
        for i,x in pivots[j][1].items():
            plus(w,i,-a*x)


def leaf(A,W,B,red,index):
    b = B.cols
    frame = basis(B.row_join(W))
    B,pairs = normal(A,frame,b)
    private = sum(j>=b for i,j in pairs)
    cross = [j for i,j in pairs if j<b<=i]
    powers = [{0:1}]
    for i,j in pairs:
        if i>=b:
            continue
        powers.append({})
        for t in range(len(powers)-1,0,-1):
            for mask,x in wedge(powers[t-1],wedge({1<<i:1},{1<<j:1})).items():
                plus(powers[t],mask,x)
    table = defaultdict(dict)
    for subset in range(1<<len(cross)):
        mask = sum(1<<j for k,j in enumerate(cross) if subset>>k&1)
        q = subset.bit_count()
        for h,v in enumerate(powers):
            w = wedge({mask:1},v)
            for t in range(private+1):
                d = t+q+h
                add(table,(d,d*red,q+2*h),w,(index,)*d)
    return B,table


def change(v,T):
    out = {}
    for mask,x in v.items():
        w = {0:x}
        for i in range(mask.bit_length()):
            if mask>>i&1:
                w = wedge(w,{1<<j:T[j,i] for j in range(T.rows) if T[j,i]})
        for m,z in w.items():
            plus(out,m,z)
    return out


def merge(B,X,Y):
    U,P = X
    V,Q = Y
    frame = basis(B.row_join(U).row_join(V))
    L = left_inverse(frame)
    b = B.cols
    table = defaultdict(dict)

    def convert(A,T):
        return [(d,r,change(v,T),trace) for (d,r,_),p in A.items()
                for v,_,trace in p.values()]
    left,right = convert(P,L*U),convert(Q,L*V)
    for d,r,v,a in left:
        for e,s,w,c in right:
            slices = defaultdict(dict)
            for m,x in wedge(v,w).items():
                slices[m>>b][m%(1<<b)] = x
            for part in slices.values():
                h = next(iter(part)).bit_count()
                add(table,(d+e,r+s,h),part,a+c)
    return B,table


def support(matrices,red=None,tree=None,witness=False):
    """Return {(number of pairs, red count)}, maximum cut dimension.
    With witness=True give a dict to tuples of variable indices instead of a set.
    """
    count = len(matrices)
    if not count:
        return ({(0,0):()} if witness else {(0,0)}),0
    if red is None:
        red = [0]*count
    assert len(red)==count and set(red)<={0,1}
    n = matrices[0].rows
    spaces = {}
    def balanced(lo,hi):
        mid = (lo+hi)//2
        return lo if hi-lo==1 else (balanced(lo,mid),balanced(mid,hi))
    if tree is None:
        tree = balanced(0,count)
    def build(t):
        if isinstance(t,int):
            A = matrices[t]
            assert A.shape==(n,n) and A==-A.T and all(x.is_Rational for x in A)
            spaces[t] = basis(A)
            return [t]
        a,b = t
        labels = build(a)+build(b)
        spaces[t] = basis(spaces[a].row_join(spaces[b]))
        return labels
    labels = build(tree)
    assert sorted(labels)==list(range(count))
    width = 0
    def run(t,outside):
        nonlocal width
        B = intersection(spaces[t],outside)
        width = max(width,B.cols)
        if isinstance(t,int):
            return leaf(matrices[t],spaces[t],B,red[t],t)
        a,b = t
        return merge(B,run(a,basis(outside.row_join(spaces[b]))),
                       run(b,basis(outside.row_join(spaces[a]))))
    _,table = run(tree,zeros(n,0))
    if witness:
        return {(d,r):next(iter(p.values()))[2] for (d,r,h),p in table.items()},width
    return {(d,r) for d,r,h in table},width


def linear_rank(matrices,tree=None):
    if not matrices:
        return 0
    m,n = matrices[0].shape
    skew = [zeros(m).row_join(A).col_join((-A.T).row_join(zeros(n))) for A in matrices]
    return max(d for d,_ in support(skew,tree=tree)[0])


def exact_matching(n,edges,tree=None):
    """Edges are (u,v,red_bit). Return red count -> perfect matching edge IDs."""
    if n%2:
        return {}
    matrices,red = [],[]
    for u,v,c in edges:
        assert 0<=u<n and 0<=v<n and u!=v
        A = zeros(n)
        A[u,v],A[v,u] = 1,-1
        matrices.append(A)
        red.append(c)
    table,_ = support(matrices,red,tree,True)
    return {r:t for (d,r),t in table.items() if 2*d==n}


def direct(matrices,red,witnesses):
    # Independent signed Pfaffian expansion on all even principal subsets.
    from functools import lru_cache
    @lru_cache(None)
    def pf(vertices):
        if not vertices:
            return {(0,)*len(red):1}
        i = vertices[0]
        out = {}
        for j in range(1,len(vertices)):
            rest = pf(vertices[1:j]+vertices[j+1:])
            for k,A in enumerate(matrices):
                a = A[i,vertices[j]]
                if a:
                    for exp,y in rest.items():
                        key = list(exp)
                        key[k] += 1
                        plus(out,tuple(key),(-1)**(j-1)*a*y)
        return out
    n = matrices[0].rows
    result = {(d,sum(a*b for a,b in zip(exp,red)),exp) for d in range(n//2+1)
              for U in combinations(range(n),2*d) for exp in pf(U)}
    for (d,r),trace in witnesses.items():
        assert (d,r,tuple(trace.count(i) for i in range(len(red)))) in result
    return {(d,r) for d,r,_ in result}


if __name__=='__main__':
    from random import Random
    rng = Random(912)
    for case in range(160):
        n = rng.randrange(2,8)
        k = rng.randrange(1,6)
        red = [rng.randrange(2) for _ in range(k)]
        matrices = []
        for i in range(k):
            A = Matrix(n,n,lambda i,j:rng.choice([0,0,0,0,1,-1]))
            if case%2:
                A = A[:,0]*A[:,1].T
            matrices.append(A-A.T)
        result,width = support(matrices,red,witness=True)
        assert set(result)==direct(matrices,red,result),(case,result,width)
    v = [eye(4)[:,i] for i in range(4)]
    edges = [(0,1),(2,3),(0,2),(1,3)]
    E = [v[i]*v[j].T-v[j]*v[i].T for i,j in edges]
    assert {r for d,r in support(E,[0,0,1,1])[0] if d==2}=={0,2}
    assert (2,0) not in support([sum(E,zeros(4))])[0]
    assert linear_rank([eye(4)[:3,:]])==3
    for _ in range(32):
        n = rng.choice([2,4,6,8])
        edges = [(i,j,rng.randrange(2)) for i,j in combinations(range(n),2)
                 if rng.randrange(3)==0]
        def covers(ids):
            return sorted(v for i in ids for v in edges[i][:2])==list(range(n))
        def weight(ids):
            return sum(edges[i][2] for i in ids)
        got = exact_matching(n,edges)
        assert set(got)=={weight(t) for t in combinations(range(len(edges)),n//2) if covers(t)}
        assert all(covers(t) and weight(t)==r for r,t in got.items())
    print('32 graph support and witness checks passed')
    print('160 signed support checks, color gap, tied cancellation and rectangular rank passed')
