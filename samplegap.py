"""Fixed-cut separation. Python 3.10+, SymPy for small explicit graphs."""
from itertools import permutations, combinations
from math import lcm

I = tuple(range(5))
A = (1,2,3,4,0)
B = (1,3,0,4,2)


def mul(*word):
    p = I
    for q in word:
        p = tuple(q[i] for i in p)
    return p


def inv(p):
    return tuple(p.index(i) for i in I)


def inverse(word):
    return [(i,inv(p)) for i,p in reversed(word)]


def program(k):
    # A pair (None,p) applies p without testing a bit.
    C = mul(A,B,inv(A),inv(B))
    assert C==(4,3,1,0,2)

    def build(start,length,target):
        if length==1:
            return [(start,target)]
        h = length//2
        x = inverse(build(start,h,A))+[(None,A)]
        y = inverse(build(start+h,length-h,B))+[(None,B)]
        w = x+y+inverse(x)+inverse(y)
        z = next(p for p in permutations(I) if mul(p,C,inv(p))==target)
        return [(None,z)]+inverse(w)+[(None,C),(None,inv(z))]

    out = []
    pending = I
    for i,p in build(0,k,A):
        if i is None:
            pending = mul(pending,p)
            continue
        q = mul(pending,p,inv(pending))
        # Peel one transposition from the left in execution order.
        for j in I:
            if q[j]!=j:
                h = q.index(j)
                t = list(I)
                t[j],t[h] = t[h],t[j]
                out.append((i,tuple(t)))
                q = mul(t,q)
        assert q==I
    assert pending==I
    return out


def one_cycle(p):
    seen = set()
    j = 0
    while j not in seen:
        seen.add(j)
        j = p[j]
    return len(seen)==len(p) and j==0


def components(edges):
    V = {v for e in edges for v in e}
    root = {i:i for i in V}
    def find(i):
        while i!=root[i]:
            root[i] = root[root[i]]
            i = root[i]
        return i
    for a,b in edges:
        root[find(a)] = find(b)
    return len(V),len({find(v) for v in V})


def graph_check(k):
    from sympy import Matrix
    word = program(k)
    N = 1<<k
    L = lcm(*range(1,N))
    m = len(word)*L+1
    query = {j*L:w for j,w in enumerate(word)}
    samples = []
    for x in range(N):
        image = []
        for r in range(m):
            i,t = query.get(r,(0,I))
            p = t if x>>i&1 else I
            image.extend(5*((r+x)%m)+p[s] for s in I)
        assert len(set(image))==5*m
        samples.append(image)
    for x,y in combinations(samples,2):
        iy = [0]*len(y)
        for i,j in enumerate(y):
            iy[j] = i
        assert one_cycle([iy[j] for j in x])
    E = {(r,5*m+c) for x in samples for r,c in enumerate(x)}
    S = {e for e in E if e[1]%5==0}
    assert len(S)==m*N and len(E-S)==4*m*N
    def cycle_dim(F):
        v,h = components(F)
        return len(F)-v+h
    true = cycle_dim(E)-cycle_dim(S)-cycle_dim(E-S)
    masks = Matrix(list({tuple(int(j%5==0)-int(row[0]%5==0) for j in row[1:])
                         for row in zip(*samples)}))
    assert masks.rank()<=k and true<=2*len(word)
    print('bits, modulus, sample lambda, true lambda, mask rank:',
          k,m,N-1,true,masks.rank())


if __name__=='__main__':
    for k in range(1,9):
        word = program(k)
        assert len(word)<=16*k*k
        for d in range(1<<k):
            p = mul(*(t for i,t in word if d>>i&1))
            assert p==(A if d else I)
    for k in (1,2,3):
        graph_check(k)
