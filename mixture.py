"""Exact finite checks for mixture.md. Python 3.10+, standard library."""
from collections import Counter
from itertools import product, combinations


def edges(s):
    return {tuple(map(int,e)) for e in s.split()}


P = [edges(s) for s in ['01 23 49 57 68','01 27 34 58 69',
     '04 12 38 57 69','04 16 23 58 79','05 12 34 68 79','05 16 27 38 49']]
E = set.union(*P)
R = edges('01 57 69')
N,Q = edges('12 34 58 69'),edges('16 23 49 58')
assert Counter(E)+Counter(Q)==Counter(N)+Counter(P[0])+Counter(P[3])+Counter(P[5])


def matchings(S):
    if not S:
        yield set()
        return
    a = min(S)
    for b in S:
        if (a,b) in E:
            for F in matchings(S-{a,b}):
                yield F | {(a,b)}


V = set(range(10))
assert list(sorted(map(sorted,matchings(V))))==sorted(map(sorted,P))
for a,b in combinations(V,2):
    S = V-{a,b}
    assert next(matchings(S),None) is not None
    seen = {min(S)}
    for _ in S:
        seen |= {v for u,v in E | {(y,x) for x,y in E} if u in seen and v in S}
    assert seen==S
ports = [(),(0,5),(0,7),(1,5),(1,7),(0,1),(5,7),(0,1,5,7)]
for port in ports:
    costs = {len(F&R) for F in matchings(V-set(port))}
    if len(port)==2 and port[0] in (0,1) and port[1] in (5,7):
        assert costs <= {0,1} and costs
    else:
        assert all((c+len(port)//2)%2==0 for c in costs)
assert [len(F&R) for F in (N,Q)]==[1,0]


for r,states in enumerate(('0654782913','0245936718','0639174528'),3):
    mates = {a:b for e in P[r] for a,b in (e,e[::-1])}
    assert set(map(int,states))==V
    assert {tuple(sorted((int(a),mates[int(b)]))) for a,b in
            zip(states,states[1:]+states[:1])}==E-P[r]


def lift(F,j):
    return {(10*j+a,10*j+b) for a,b in F}


def summed(sets):
    return set.union(*sets)


def ordered(a,b):
    return tuple(sorted((a,b)))


def check_return(F,M,expected,red):
    # Recover an alternating tour from edge counts, without stored state lists.
    add = F-Counter(M)-Counter(M)
    remove = Counter(M)+Counter(M)-F
    mates = {a:b for e in M for a,b in (e,e[::-1])}
    assert sum(add[e] for e in red)==expected
    def search(a,start,seen,left,neg):
        if not left:
            return start==a and not neg
        if a in seen:
            return False
        for e in left:
            if a not in e:
                continue
            b = sum(e)-a
            f = ordered(b,mates[b])
            if neg[f] and search(mates[b],start,seen|{a},
                                 left-Counter([e]),neg-Counter([f])):
                return True
        return False
    a,b = next(iter(add))
    assert search(a,a,set(),add,remove) or search(b,b,set(),add,remove)


def check(ref):
    m = len(ref)
    parts = [lift(P[r],j) for j,r in enumerate(ref)]
    M = summed(parts)
    joins = [[{ordered(10*j+a,10*((j+1)%m)+b)
               for a,b in enumerate(order)} for order in ((5,7),(7,5))]
             for j in range(m)]
    cross = summed([B for pair in joins for B in pair])
    G = summed([lift(E,j) for j in range(m)]) | cross
    red = summed([lift(R,j) for j in range(m)]) | cross
    assert not M & red
    for j in range(m):
        k = (j+1)%m
        W = Counter()
        H = Counter()
        def put(A,count):
            assert A<=G and len(A&red)<=4
            assert sorted(x for e in A for x in e)==list(range(10*m))
            H.update({e:count for e in A})
        for i in range(3,6):
            F = Counter(lift(E-P[i],j))
            F.update({e:2 for e in M-parts[j]})
            check_return(F,M,3,red)
            for B in joins[j]:
                removed = lift(edges('01'),j)|lift(edges('57'),k)
                J = F.copy()
                J.subtract(parts[k])
                J.update(lift(P[0],k))
                J.subtract(removed)
                J.update(B)
                assert min(J.values())>=0
                check_return(+J,M,5,red)
                W.update(+J)
        for i,weight in enumerate((0,0,3,1,1,1)):
            put((M-parts[j])|lift(P[i],j),weight)
        for i in (0,1):
            B = joins[j][i]
            T = ((M-parts[j]-parts[k])|lift(P[i],j)|lift(P[0],k)|B)-removed
            put(T,3)
        assert H==W
        if not j:
            covered = set()
        covered.update(+H)
    assert covered==G


if __name__=='__main__':
    # Every adjacent reference pair occurs, including equal choices.
    for a,b in product(range(3,6),repeat=2):
        check([a,b]*3)
    check([3,4,5,5,4,3,4,5])
    print('Local enumeration, identity, simple returns, cost, full support and mixtures OK')

