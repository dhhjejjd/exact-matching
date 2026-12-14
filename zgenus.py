"""Checks for zgenus.md. Python 3, standard library."""
from itertools import combinations, permutations, product
from math import comb


def rank(vectors):
    piv = {}
    for x in vectors:
        while x:
            p = x.bit_length()
            if p not in piv:
                piv[p] = x
                break
            x ^= piv[p]
    return len(piv)


def monomial(i,j,d):
    # Coordinate 0 means the constant. Diagonal squares are linear.
    i,j = sorted((i,j))
    if not i or i==j:
        return 1<<j
    return 1<<(d+1+comb(j-1,2)+i-1)


def check_ideal(n):
    # Use the nonzero row/column minor as free coordinates.
    d = (n-1)**2
    variables = {}
    for i,j in product(range(n),repeat=2):
        terms = [1+(a-1)*(n-1)+b-1 for a,b in product(range(1,n),repeat=2)
                 if i in (0,a) and j in (0,b)]
        if (i==0)^(j==0) or (i==j==0 and n%2):
            terms.append(0)
        variables[i,j] = terms
    def conflicts():
        for e,f in combinations(variables,2):
            if e[0]==f[0] or e[1]==f[1]:
                row = 0
                for i,j in product(variables[e],variables[f]):
                    row ^= monomial(i,j,d)
                yield row
    def evaluations():
        for p in permutations(range(n)):
            free = [1+(i-1)*(n-1)+p[i]-1 for i in range(1,n) if p[i]]
            row = 1+sum(1<<i for i in free)
            yield row+sum(monomial(i,j,d) for i,j in combinations(free,2))
    a,b = rank(conflicts()),rank(evaluations())
    assert a+b==1+d+comb(d,2)
    print(n,a,b)


def lift(n):
    L = 2*(n+1)
    E = [(v,v-v%L+(v+1)%L,v%2) for v in range(2*n*L)]
    E.extend((L*i,L*(i+n),0) for i in range(n))
    for i,j in product(range(n),repeat=2):
        t = 1+(i+j)%n
        E.append((L*i+2*t+1,L*(n+j)+2*(n+1-t)+1,0))
    return L,E


def parity(p):
    return sum(x>y for x,y in combinations(p,2))%2


def check_lift(n):
    L,E = lift(n)
    N = 2*n*L
    weights = {tuple(sorted((u,v))):z for u,v,z in E}
    assert len(weights)==len(E)
    assert sorted(x//2 for u,v,z in E[N:] for x in (u,v))==list(range(N//2))
    assert all((u%2)^(v%2)^(u>=N//2)^(v>=N//2) for u,v,z in E)
    # Each cell of the permutation matrix supplies one local bundle.
    bundles = {}
    for i,j in product(range(n),repeat=2):
        u,v,_ = E[N+n+i*n+j]
        edges = [(u,v)]
        for w in (u,v):
            s = w-w%L
            edges.extend((a,a+1) for a in range(s+1,w,2))
            edges.extend((a,a+1) for a in range(w+1,s+L,2))
        bundles[i,j] = edges
    # Test that the sign difference is an affine function of the cells.
    rows = []
    for p in permutations(range(n)):
        F = [(a,b) for a,b,z in E[N:N+n]]
        for i,j in enumerate(p):
            F.extend(bundles[i,j])
        seq = [v for e in F for v in e]
        assert sorted(seq)==list(range(N))
        assert sum(weights[e] for e in F)==N//4
        coeff = 1+sum(2<<(i*n+j) for i,j in enumerate(p))
        rows.append(2*coeff+(parity(seq)^parity(p)))
    assert rank(rows)==rank(x>>1 for x in rows)


if __name__=="__main__":
    print("n, conflict span dimension, evaluation rank")
    for n in range(2,9):
        check_ideal(n)
    for n in range(2,7):
        check_lift(n)
    print("all midpoint lifts through n=6 passed")
