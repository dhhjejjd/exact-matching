"""Finite checks for rectangle.md. Python 3, standard library."""
from itertools import combinations,permutations,product
from collections import Counter
from random import Random
from math import comb


def parity(p):
    return sum(a>b for a,b in combinations(p,2))%2


def term(S,p):
    z = (-1)**parity(p)
    for i,j in enumerate(p):
        z *= S[i][j]
    return z


def check_minors():
    # Exhaust normalized sign matrices. Row and column signs preserve zeros.
    for n in range(2,5):
        max_live = 0
        for signs in product([-1,1],repeat=(n-1)**2):
            S = [[1 if i*j==0 else signs[(i-1)*(n-1)+j-1]
                  for j in range(n)] for i in range(n)]
            live = 0
            for a,b in combinations(range(n),2):
                D = S[0][a]*S[1][b]-S[0][b]*S[1][a]
                live += int(D!=0)
                for tail in permutations(sorted(set(range(n))-{a,b})):
                    lhs = term(S,(a,b)+tail)+term(S,(b,a)+tail)
                    rhs = D*(-1)**parity((a,b)+tail)
                    for i,j in enumerate(tail,2):
                        rhs *= S[i][j]
                    assert lhs==rhs
            max_live = max(max_live,live)
        assert max_live==n*n//4
    for n in range(2,14):
        assert max(sum(a!=b for a,b in combinations(p,2))
                   for p in product([0,1],repeat=n))==n*n//4


def build(t):
    # Local order: the 3t left cycles, then the 3t right cycles.
    n = 48*t
    edges = [(v,v-v%8+(v+1)%8,v%2) for v in range(n)]
    for i in range(3*t):
        j = (i+3)%(3*t)
        edges.append((8*i,8*(3*t+j),0))
    ports = {}
    for h,i,j in product(range(t),range(3),range(3)):
        a = 1+(i+j)%3
        u = 8*(3*h+i)+2*a+1
        v = 8*(3*t+3*h+j)+2*(4-a)+1
        ports[h,i,j] = (u,v)
        edges.append((u,v,0))
    return n,edges,ports


def lift(t,choices,ports):
    n = 48*t
    F = [(8*i,8*(3*t+(i+3)%(3*t))) for i in range(3*t)]
    for h,p in enumerate(choices):
        for i,j in enumerate(p):
            u,v = ports[h,i,j]
            F.append((u,v))
            for w in (u,v):
                s = w-w%8
                F.extend((a,a+1) for a in range(s+1,w,2))
                F.extend((a,a+1) for a in range(w+1,s+8,2))
    return F


def check_family(t):
    rng = Random(71)
    n,E,P = build(t)
    G = {tuple(sorted((u,v))):z for u,v,z in E}
    assert len(G)==len(E)
    assert max(Counter(v for e in G for v in e).values())==3
    assert len({v//2 for e in E[n:] for v in e[:2]})==2*(len(E)-n)
    assert all((a%2)^(b%2)^(a>=n//2)^(b>=n//2) for a,b in G)
    seen = {0}
    for _ in range(n):
        for u,v in G:
            if u in seen or v in seen:
                seen.update((u,v))
    assert len(seen)==n
    permutations3 = list(permutations(range(3)))
    twists = [{e:rng.choice([-1,1]) for e in G} for _ in range(4)]
    tables = [dict() for _ in twists]
    used = set()
    for key in product(range(6),repeat=t):
        F = lift(t,[permutations3[j] for j in key],P)
        assert sorted(v for e in F for v in e)==list(range(n))
        assert sum(G[e] for e in F)==n//4
        used.update(F)
        sign = (-1)**parity([v for e in F for v in e])
        for S,T in zip(twists,tables):
            s = sign
            for e in F:
                s *= S[e]
            T[key] = s
    assert all((a,b) in used for a,b,_ in E[n:])
    for T in tables:
        zero = (0,)*t
        factors = [[T[zero[:h]+(i,)+zero[h+1:]]*T[zero] for i in range(6)]
                   for h in range(t)]
        for row in factors:
            assert sum(x<0 for x in row)%2==1
        for key,s in T.items():
            val = T[zero]
            for h,j in enumerate(key):
                val *= factors[h][j]
            assert val==s


if __name__=="__main__":
    check_minors()
    for t in range(1,5):
        check_family(t)
    L = [1,1,1,3]
    for n in range(4,101):
        b = n*n//4
        d = L[n-2]
        a = d%2
        L.append(max(L[n-1],(comb(n,2)*(d+a)+b-1)//b-a))
    print("minors, cuts and midpoint families passed. Recurrence L(100) =",L[100])
