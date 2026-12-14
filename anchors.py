"""Deterministic two-anchor algorithm. Requires NetworkX 3.x and integer.py."""
from itertools import combinations
from integer import cycles, val, extreme, end_search, nodes, subset


def edge(i,j):
    return (i,j) if i<j else (j,i)


def shortcut(F,w,L):
    """Return true if no bad oriented list of L edges exists."""
    def bad(left,heads,depth):
        if depth==L:
            return True
        for e in left:
            for u,v in (e,e[::-1]):
                if all(edge(t,u) not in w for t in heads):
                    if bad(left-{e},heads+[v],depth+1):
                        return True
        return False
    return not bad(F,[],0)


def order(A,B,C):
    f,g = {},{}
    for e in C:
        i,j = e
        m = f if e in A else g
        m[i],m[j] = j,i
    x = min(f)
    P = []
    for _ in range(len(C)//2):
        P.append((x,f[x]))
        x = g[f[x]]
    assert x==P[0][0]
    return P


def intervals(P,T,w):
    # Maximize number of covered samples over disjoint inclusive intervals.
    dp = [0]
    pred = []
    for j,b in enumerate(T):
        score,i0 = dp[-1],j+1
        for i in range(j-9):
            if edge(P[b][1],P[T[i]][0]) in w and dp[i]+j+1-i>score:
                score,i0 = dp[i]+j+1-i,i
        dp.append(score)
        pred.append(i0)
    j = len(T)-1
    while j>=0:
        i = pred[j]
        if i<=j:
            yield T[i],T[j]
            j = i-1
        else:
            j -= 1


def pack(A,B,w,L):
    out = []
    width = val(B,w)-val(A,w)
    for C in cycles(A,B):
        gain = val(B&C,w)-val(A&C,w)
        if not gain:
            continue
        if gain<60*L:
            out.append((C,gain))
            continue
        P = order(A,B,C)
        samples = []
        total = 0
        for i,(u,v) in enumerate(P):
            if total==len(samples) and total<gain:
                samples.append(i)
            total += w[edge(v,P[(i+1)%len(P)][0])]-w[edge(u,v)]
        assert len(samples)==total==gain
        start = 0
        while start<gain:
            stop = start+60*L if gain-start>=120*L else gain
            for a,b in intervals(P,samples[start:stop],w):
                seq = P[a:b+1]
                Z = frozenset([edge(*e) for e in seq]+
                     [edge(v,seq[(i+1)%len(seq)][0]) for i,(_,v) in enumerate(seq)])
                out.append((Z,val(Z-A,w)-val(Z&A,w)))
            start = stop
    assert all(1<=g<=120*L for Z,g in out)
    assert 3*sum(g for Z,g in out)>=2*width
    return out


def period(gains,L):
    C = max(gains,default=1)
    d = 1
    while True:
        R = C//d
        for q in range(2,R+1):
            if sum(g for g in gains if g%(q*d))<C*(4*L*(d-1)+102*R):
                gains = [g for g in gains if not g%(q*d)]
                d *= q
                break
        else:
            return d


def pairings(V,w):
    if not V:
        yield frozenset()
        return
    i = min(V)
    for j in sorted(V-{i}):
        if (i,j) in w:
            for M in pairings(V-{i,j},w):
                yield M|{(i,j)}


def nearby(A,w,h):
    for t in range(min(h,len(A))+1):
        for Q in combinations(sorted(A),t):
            for H in pairings(nodes(Q),w):
                if H.isdisjoint(Q):
                    yield (A-set(Q))|H


def restore(Y,packed,w,k):
    available = [(Z,g) for Z,g in packed if val(Z-Y,w)-val(Z&Y,w)==g
                 and len(Z&Y)*2==len(Z)]
    pick = subset([g for Z,g in available],k-val(Y,w))
    if pick is None:
        return None
    for i in pick:
        Y ^= available[i][0]
    return Y


def colorful(A,w,h,d,k):
    """Find a radius-h representative of residue k by bit projections."""
    need = (k-val(A,w))%d
    if not need:
        return A
    h = min(h,len(A))
    if h<2:
        return None
    base = sorted(A)
    states = [x for e in base for x in (e,e[::-1])]
    width = (len(base)-1).bit_length()
    # If h is large, the identity coloring alone is enough.
    limit = min(width,h*(h-1)//2)
    for bits in combinations(range(width),limit):
        color = {e:1<<sum(((i>>b)&1)<<j for j,b in enumerate(bits))
                 for i,e in enumerate(base)}
        found = {}
        for s in states:
            start = edge(*s)
            table = {(s,color[start],0):frozenset()}
            for size in range(1,h+1):
                nxt = {}
                for ((u,v),mask,r),path in table.items():
                    f = edge(u,v)
                    link = edge(v,s[0])
                    if size>1 and link in w:
                        key = mask,(r+w[link]-w[f])%d
                        Z = path|{f,link}
                        if key[1]==need:
                            return A^Z
                        found[key] = Z
                    if size<h:
                        for x,y in states:
                            bit = color[edge(x,y)]
                            link = edge(v,x)
                            if not mask&bit and link in w:
                                key = (x,y),mask|bit,(r+w[link]-w[f])%d
                                nxt[key] = path|{f,link}
                table = nxt
                if not table:
                    break
        unions = {(0,0):frozenset()}
        for (m,r),Z in found.items():
            for (s,t),Q in list(unions.items()):
                if s&m or (s|m).bit_count()>h:
                    continue
                if (t+r)%d==need:
                    return A^(Z|Q)
                unions[s|m,(t+r)%d] = Z|Q
    return None


def solve(V,w,k,L,anchors=None,use_colors=True):
    """0/1 weights. Reject uncertified anchors with ValueError, never as a no."""
    V = set(V)
    if L<2 or not all(x in (0,1) for x in w.values()):
        raise ValueError("need L>=2 and binary weights")
    low = extreme(V,w)
    if low is None:
        return None
    high = extreme(V,w,True)
    a,b = val(low,w),val(high,w)
    if not a<=k<=b:
        return None
    A,B = (low,high) if anchors is None else map(frozenset,anchors)
    for M,c in ((A,a),(B,b)):
        if nodes(M)!=V or len(M)*2!=len(V) or val(M,w)!=c:
            raise ValueError("incorrect anchor")
    if k-a>b-k:
        A,B = B,A
        w = {e:1-x for e,x in w.items()}
        k = len(A)-k
    if not shortcut(A,w,L):
        raise ValueError("chosen side fails shortcut test")
    packed = pack(A,B,w,L)
    M = restore(A,packed,w,k)
    if M is not None:
        return M
    gains = [g for Z,g in packed]
    C = max(gains,default=1)
    E = C*C*(8*L+310)
    gap = k-val(A,w)
    # Optional direct test for smaller instances, using g=d as unit coins.
    d = None
    for s in sorted(set(gains)):
        h = 4*L*(s-1)
        if gains.count(s)>=h+C//s-1 and h<=gap<=sum(g for g in gains if g%s==0)-h*C:
            d = s
            break
    if d is None and b-a>=6*E and gap>=E:
        d = period(gains,L)
    if d is not None:
        h = 4*L*(d-1)
        reps = [colorful(A,w,h,d,k)] if use_colors else nearby(A,w,h)
        for Y in reps:
            if Y is None:
                return None
            if (k-val(Y,w))%d==0:
                result = restore(Y,packed,w,k)
                assert result is not None
                return result
        return None
    return next((M for M in end_search(V,w,gap) if val(M,w)==k),None)

