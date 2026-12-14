"""One-color patches with sparse holes. Needs sides.py and NetworkX.
Patch = (L,R) where each dict maps a vertex to its outgoing holes
on the other side. Others (except self-pairs) are blue.
"""
from itertools import combinations_with_replacement, product, combinations
from math import isqrt
from random import Random
import networkx as nx
import sides


def allowed(P,u,v):
    return u!=v and v not in P[0][u] and u not in P[1][v]


def primes(n,bound):
    # If bound >= n, the identity already fits the alphabet.
    if bound>=n:
        yield max(n,1)
        return
    left = 1+bound*bound*n.bit_length()
    p = 1
    while left:
        p += 1
        if all(p%q for q in range(2,isqrt(p)+1)):
            yield p
            left -= 1


def small_rules(P,m,limit):
    pool = []
    for a,b in product(*[{v%m for v in D} for D in P]):
        X = {u for u,S in P[0].items() if u%m==a and all(v%m!=b for v in S)}
        Y = {u for u,S in P[1].items() if u%m==b and all(v%m!=a for v in S)}
        if X and Y:
            pool.append((X,Y))
    for t in range(min(limit,len(P[0]),len(P[1]))+1):
        yield from combinations_with_replacement(pool,t)


def assign(n,red,rules,k):
    # Each rule is (left slots, right slots, free left, free right).
    # Slots are mandatory red dummies. Each pair of slots pre-pays
    # one unit of the requested blue count.
    A = [{} for _ in range(n)]
    R = {e:0 for e in red}
    dummy,B = {},{}
    for j,rule in enumerate(rules):
        assert len(rule[0])==len(rule[1])
        k -= len(rule[0])
        B[2*j,2*j+1] = 0
        for i in (0,1):
            for u in rule[i+2]:
                A[u][2*j+i] = 0
            for pool in rule[i]:
                v = len(A)
                dummy[v] = 2*j+i
                A.append({})
                for u in pool:
                    R[u,v] = 0
    if k<0:
        return None
    z = sides.solve(R,A,B,2*len(rules),k)
    if z is None:
        return None
    edges = []
    groups = [set() for _ in range(2*len(rules))]
    for u,v,i,j in z[1]:
        if i>=0:
            groups[i].add(u)
            groups[j].add(v)
        elif v>=n:
            groups[dummy[v]].add(u)
        else:
            edges.append((u,v))
    return edges,[(groups[2*j],groups[2*j+1]) for j in range(len(rules))]


def realize(patches,result):
    red,groups = result
    blue = []
    for P,(X,Y) in zip(patches,groups):
        G = nx.Graph()
        G.add_edges_from((u,v) for u in X for v in Y if allowed(P,u,v))
        M = nx.max_weight_matching(G,maxcardinality=True)
        if len(M)!=len(X):
            return None
        blue.extend(tuple(sorted(e)) for e in M)
    return red,blue


def repair_rules(P,S,d,D):
    H = [{v for v in P[i] if sum(v not in P[1-i][u] for u in S[1-i])<D+7*d}
         for i in (0,1)]
    assert all(len(Z)<=2*d for Z in H)
    free = [set(P[i])-H[i] for i in (0,1)]
    # Guess disjoint protected pairs. None means an unnamed light partner.
    pool = []
    for a,b in product([None]+sorted(H[0]),[None]+sorted(H[1])):
        if a is None and b is None:
            continue
        X = {a} if a is not None else {u for u in free[0] if allowed(P,u,b)}
        Y = {b} if b is not None else {v for v in free[1] if allowed(P,a,v)}
        if X and Y and (a is None or b is None or allowed(P,a,b)):
            pool.append((X,Y))
    # Each protected pair uses a distinct heavy name, so no repetition.
    for t in range(sum(map(len,H))+1):
        for seq in combinations(pool,t):
            q = max(0,len(S[0])-D-4*d)
            slots = [[e[i] for e in seq]+[free[i]&S[i]]*q for i in (0,1)]
            yield (*slots,*free)


def finish(n,red,patches,k,rules,large,d,D):
    z = assign(n,red,rules,k)
    if z is None:
        return None
    good = realize(patches,z)
    if good is not None:
        return good
    def rec(j,out):
        if j==len(rules):
            w = assign(n,red,out,k)
            if w is not None:
                ans = realize(patches,w)
                assert ans is not None
                return ans
            return None
        if j not in large:
            return rec(j+1,out+[rules[j]])
        for rule in repair_rules(patches[j],z[1][j],d,D):
            ans = rec(j+1,out+[rule])
            if ans is not None:
                return ans
        return None
    return rec(0,[])


def solve(n,red,patches,k,d,bounded=False):
    # In bounded mode all hole degrees, including incoming ones, are <=d.
    p = len(patches)
    assert p and d>=1
    for P in patches:
        for i in (0,1):
            for v,S in P[i].items():
                assert S<=set(P[1-i]) and len(S)<=d
                if bounded:
                    assert len(S|{u for u,T in P[1-i].items() if v in T})<=d
    if not 0<=2*k<=n or n%2:
        return None
    D = 64*p*p*d
    C = 2*d if bounded else 2*(D+7*d)
    for m in primes(n,2*p*C*(1+d)):
        def rec(j,left,rules,large):
            if j==p:
                return finish(n,red,patches,k,rules,large,d,D)
            P = patches[j]
            if min(left,len(P[0]),len(P[1]))>=C:
                X,Y = map(set,P)
                rule = ([X]*C,[Y]*C,X,Y)
                ans = rec(j+1,left-C,rules+[rule],large|{j})
                if ans is not None:
                    return ans
            for seq in small_rules(P,m,min(C-1,left)):
                rule = ([a for a,b in seq],[b for a,b in seq],set(),set())
                ans = rec(j+1,left-len(seq),rules+[rule],large)
                if ans is not None:
                    return ans
            return None
        ans = rec(0,k,[],set())
        if ans is not None:
            return ans
    return None


def check_large():
    # Local repair at a scaled-down budget D=1. A star of holes
    # forces either deletion of vertex zero or use of its unique neighbor.
    P = ({i:set() for i in range(17)},
         {v:({0} if v!=33 else set()) for v in range(17,34)})
    S = (set(range(16)),set(range(17,33)))
    assert realize([P],([(16,33)],[S])) is None
    successes = 0
    for r in repair_rules(P,S,1,1):
        out = assign(34,[(16,33),(16,17),(0,33)],[r],16)
        if out is not None:
            assert realize([P],out) is not None
            successes += 1
    assert successes==2
    print('successful repair branches',successes)
    t = 142
    P = ({i:set() for i in range(t+1)},
         {v:({0} if v!=2*t+1 else set()) for v in range(t+1,2*t+2)})
    red = [(t,2*t+1),(t,t+1),(0,2*t+1)]
    a,b = solve(2*t+2,red,[P],t,1)
    assert len(b)==t and a in ([(t,t+1)],[(0,2*t+1)])
    assert sorted(x for e in a+b for x in e)==list(range(2*t+2))
    print('full-threshold star',len(b))
    # Full thresholds, verify the retained-set implication with many collisions.
    for d in (1,2,3):
        D = 64*d
        t = 2*(D+7*d)
        P = ({i:set() for i in range(t)},
             {v:set(range(d)) for v in range(t,2*t)})
        S = tuple(map(set,P))
        rule = next(repair_rules(P,S,d,D))
        assert rule[2]==set(range(d,t)) and len(rule[0])==t-D-4*d


if __name__=='__main__':
    rng = Random(50)
    tests = 0
    for bounded in (False,True):
        for trial in range(12):
            n = 6
            V = range(n)
            patches = []
            blue = set()
            for j in range(1+trial%2):
                l = rng.sample(list(V),3)
                r = rng.sample(list(V),3)
                P = ({u:{v} for u,v in zip(l,r)},{v:set() for v in r})
                if not bounded:
                    P = ({u:{r[0]} for u in l},{v:set() for v in r})
                patches.append(P)
                blue.update(tuple(sorted((u,v))) for u in l for v in r if allowed(P,u,v))
            red = {e for e in combinations(V,2) if e not in blue and rng.random()<.55}
            ans = sides.brute({e:0 for e in red},[{i:0} for i in V],{e:0 for e in blue})
            for k in range(4):
                z = solve(n,red,patches,k,1,bounded)
                assert (z is not None)==(k in ans)
                if z:
                    a,b = z
                    assert set(a)<=red and set(b)<=blue and len(b)==k
                    assert sorted(x for e in a+b for x in e)==list(V)
                tests += 1
    print('support and witness tests',tests)
    check_large()

