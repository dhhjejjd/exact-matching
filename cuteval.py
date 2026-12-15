"""Full Pfaffian coefficient tests with a moving cut space. Python 3.10+, SymPy."""
from collections import defaultdict
from itertools import product
from sympy import zeros, eye, Matrix, S
from cutwedge import basis, intersection, add


def pf(A):
    # Alternating elimination with simultaneous row and column swaps.
    A = Matrix(A)
    value = S.One
    for i in range(0,A.rows,2):
        j = next((j for j in range(i+1,A.cols) if A[i,j]),None)
        if j is None:
            return S.Zero
        if j!=i+1:
            A.row_swap(j,i+1)
            A.col_swap(j,i+1)
            value = -value
        p = A[i,i+1]
        value *= p
        for a in range(i+2,A.rows):
            for b in range(a+1,A.rows):
                A[a,b] -= (A[i,a]*A[i+1,b]-A[i,b]*A[i+1,a])/p
                A[b,a] = -A[a,b]
    return value


def evaluate(poly,t):
    A = zeros(poly[0].rows)
    for C in reversed(poly):
        A = t*A+C
    return A


def coefficients(polys,tree=None):
    """polys[i][j] is the rational skew matrix multiplying x_i y^j.
    Returns {attainable y exponent: witnessing tuple of x values}, sampled width.
    """
    m = len(polys)
    N = polys[0][0].rows
    assert N>0 and N%2==0
    assert all(p and all(A.shape==(N,N) and A==-A.T and all(v.is_Rational for v in A)
                         for A in p) for p in polys)
    n = N//2
    size = n*(max(map(len,polys))-1)+1
    def split(a,b):
        mid = (a+b)//2
        return a if a+1==b else (split(a,mid),split(mid,b))
    if tree is None:
        tree = split(0,m)
    ids = {}
    def visit(t):
        ids[t] = [t] if isinstance(t,int) else visit(t[0])+visit(t[1])
        return ids[t]
    labels = visit(tree)
    assert sorted(labels)==list(range(m))
    samples = []
    for y in range(size):
        mats = [evaluate(p,y) for p in polys]
        if basis(Matrix.hstack(*mats)).cols==N:
            samples.append((y,mats))
    if not samples:
        return {},0
    width = 0
    def run(t):
        nonlocal width
        if isinstance(t,int):
            choices = ({t:i} for i in range(n+1))
        else:
            choices = (a|b for a,b in product(run(t[0]),run(t[1])))
        inside = ids[t]
        outside = sorted(set(range(m))-set(inside))
        tests = []
        for y,mats in samples:
            U = basis(Matrix.hstack(*(mats[i] for i in inside)))
            V = basis(Matrix.hstack(*(mats[i] for i in outside))) if outside else zeros(N,0)
            B = intersection(U,V)
            width = max(width,B.cols)
            F = basis(B.row_join(V))
            for mask in range(1<<B.cols):
                J = [i for i in range(B.cols) if mask>>i&1]+list(range(B.cols,F.cols))
                if len(J)%2==0:
                    tests.append((y,mask,mats,F[:,J]))
        table = defaultdict(dict)
        for a in choices:
            v = {}
            last = None
            for y,mask,mats,C in tests:
                if y!=last:
                    A = sum((a[i]*mats[i] for i in inside),zeros(N))
                    last = y
                bordered = A.row_join(C).col_join((-C.T).row_join(zeros(C.cols)))
                value = pf(bordered)
                if value:
                    v[y,mask] = value
            add(table,0,v,a)
            if len(table[0])==len(tests):
                break
        return [a for _,_,a in table[0].values()]
    witnesses = {}
    interpolation = Matrix([[S(y)**j for j in range(size)] for y in range(size)]).inv()
    for a in run(tree):
        values = zeros(size,1)
        for y,mats in samples:
            values[y] = pf(sum((a[i]*mats[i] for i in range(m)),zeros(N)))
        for j,x in enumerate(interpolation*values):
            if x:
                witnesses[j] = tuple(a[i] for i in range(m))
    return witnesses,width


def reference(polys):
    # Signed expansion without evaluation or interpolation.
    def expand(I):
        if not I:
            return {(0,(0,)*len(polys)):1}
        out = defaultdict(int)
        for j in range(1,len(I)):
            tail = expand(I[1:j]+I[j+1:])
            for i,p in enumerate(polys):
                for h,A in enumerate(p):
                    v = A[I[0],I[j]]
                    if v:
                        for (d,e),a in tail.items():
                            f = list(e)
                            f[i] += 1
                            out[d+h,tuple(f)] += (-1)**(j-1)*a*v
        return {k:v for k,v in out.items() if v}
    return expand(list(range(polys[0][0].rows)))


def check(polys,tree=None):
    from math import prod
    ref = reference(polys)
    ans,width = coefficients(polys,tree)
    assert set(ans)=={d for d,_ in ref}
    for k,a in ans.items():
        assert sum(v*prod(x**j for x,j in zip(a,e)) for (d,e),v in ref.items() if d==k)
    return ans,width


if __name__=='__main__':
    from random import Random
    rng = Random(703)
    def edge(u,v):
        return u*v.T-v*u.T
    a,b,c,d = [eye(4)[:,i] for i in range(4)]
    # (1+y)(1-y) has a missing middle coefficient.
    result,w = check([[edge(a,b),edge(a,b)],[edge(c,d),-edge(c,d)]])
    assert set(result)=={0,2} and w==0
    # Moving complementary planes, singular total span at y=0.
    result,w = check([[edge(a,b),edge(c,b)],[edge(a,d)]])
    assert set(result)=={1} and w==0
    for t in range(60):
        N = rng.choice([2,4,6] if t<5 else [2,4])
        polys = []
        for i in range(rng.randrange(1,5)):
            p = []
            for h in range(rng.randrange(1,4)):
                X = Matrix(N,N,lambda i,j:rng.choice([0,0,0,1,-1]))
                p.append(X-X.T)
            polys.append(p)
        check(polys)
    print('60 signed polynomial tests and two width-zero regressions passed')
