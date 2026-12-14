"""Exact rank certificates for rings.md. Python standard library."""
from fractions import Fraction
from itertools import combinations,permutations,product


def rank(rows):
    basis = {}
    for row in rows:
        a = list(map(Fraction,row))
        for i in range(len(a)):
            if not a[i]:
                continue
            if i not in basis:
                basis[i] = [t/a[i] for t in a]
                break
            a = [x-a[i]*y for x,y in zip(a,basis[i])]
    return len(basis)


def check(t):
    n = len(t)
    # Coordinates: n gaps, n port corrections and n direct lengths.
    # The last two groups have unused entries at nonshared positions.
    links = []
    for i in range(n):
        if t[i]=='S':
            v = [0]*(3*n)
            v[2*n+i] = 1
            links.append(({i},v))
        for d in range(1,n):
            path = [(i+r)%n for r in range(d+1)]
            j = path[-1]
            for left,right in [('X','Y'),('Y','X')]:
                if t[i] not in (left,'S') or t[j] not in (right,'S'):
                    continue
                v = [0]*(3*n)
                for k in path[:-1]:
                    v[k] = 1
                if t[i]=='S' and left=='Y':
                    v[n+i] = 1
                if t[j]=='S' and right=='Y':
                    v[n+j] = -1
                links.append((set(path),v))
    eq = [[x+y for x,y in zip(a,b)] for (I,a),(J,b) in combinations(links,2)
          if I.isdisjoint(J)]
    r = rank(eq)
    assert r==rank(eq+[[1]*n+[0]*(2*n)])
    return r


def switches():
    for x,y,s,t in product(range(2),repeat=4):
        choices = [(i,j) for i,j in product(range(2),repeat=2)
                   if x^y^s^t^i^j]
        assert len(choices)==2
        assert all({p[k] for p in choices}=={0,1} for k in (0,1))


if __name__=='__main__':
    switches()
    for word in ('XXXYYY','SXXYY','SSXY','SSS'):
        orders = sorted(set(permutations(word)))
        ranks = [check(t) for t in orders]
        print(word,len(ranks),'orders, ranks',sorted(set(ranks)))
