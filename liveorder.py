"""Compressed checks of liveorder.md. Python >=3.10, NetworkX."""
from itertools import combinations
from random import Random
import networkx as nx

P = 1000000007


def lock_test(m,r):
    s = 4*r+6
    n = m+s
    jumps = [(i,(i+j)%n) for i in range(n) for j in range(1,s+1)]
    links = jumps+[(i,i) for i in range(n)]
    trials = 0
    for h in range(1,r+2):
        for F in combinations(links,h):
            rows = {i for i,j in F}
            cols = {j for i,j in F}
            if len(rows)!=h or len(cols)!=h:
                continue
            untouched = set(range(m,n))-rows-cols
            keep = max(0,h+1-s+len(untouched))
            idle = set(sorted(untouched)[keep:])
            R = set(range(n))-rows-idle
            C = set(range(n))-cols-idle
            H = nx.Graph()
            H.add_nodes_from(R)
            H.add_edges_from((i,j+n) for i,j in jumps if i in R and j in C)
            assert len(nx.bipartite.maximum_matching(H,top_nodes=R))==2*len(R)
            assert s-len(idle)-sum(i==j and i>=m for i,j in F)<=2*h
            trials += 1
    print('sets of locked incidences checked',trials)


def add(D,k,c):
    D[k] = (D.get(k,0)+c)%P


def expand(m,s,arms,locked,weights):
    """Signed subset DP. Track active reserves, low count, medium degree.
    At the center a medium sum vanishes. Its first derivative is b_i.
    """
    n = m+s
    free = range(int(arms),n)
    dp = {(0,0,0,0):1}
    A,b,J,U = weights
    for i in free:
        choices = [(i,0,0,0,A[i])] if i<m else [(i,0,0,0,U[i])]
        if i<m:
            choices.append((i,0,1,1,b[i]))
        choices += [(j,int(i>=m),1,0,J[i,j]) for j in free if 1<=(j-i)%n<=s]
        if locked and i==m-1:
            choices = [e for e in choices if e[0]==m]
        nxt = {}
        for (mask,q,k,h),x in dp.items():
            for j,d,c,e,w in choices:
                if mask>>j&1 or q+d>4:
                    continue
                sign = (-1)**((mask>>j).bit_count())
                add(nxt,(mask|1<<j,q+d,k+c,h+e),sign*x*w)
        dp = nxt
    return {(q,k,h):x for (_,q,k,h),x in dp.items() if x}


def check():
    r,m = 1,2
    s,Q = 4*r+6,2*(r+1)
    n,B,M = m+s,4*Q,2*Q*m
    tau = M-Q*(m+1)
    rng = Random(5701)
    def val():
        return rng.randrange(1,P)
    def multiply(dp,loc):
        out = {}
        for (q,k,h,p),x in dp.items():
            for (a,c,d,f),y in loc.items():
                if q+a<=Q and k+c<=M and p+f<=1:
                    add(out,(q+a,k+c,h+d,p+f),x*y)
        return out
    base = {(0,0,0,0):1}
    pinned = base.copy()
    expected = [1]
    for j in range(B):
        A = [val() for _ in range(m)]
        # Pair opposite gains with distinct slopes for the medium paths.
        b = [sum(val()*(pow(3,8*(j*m+i)+2*l,P)-pow(3,8*(j*m+i)+2*l+1,P))
                 for l in range(2))%P for i in range(m)]
        J = {(i,(i+k)%n):val() for i in range(n) for k in range(1,s+1)}
        U = [val() for _ in range(n)]
        w = (A,b,J,U)
        normal = expand(m,s,False,False,w)
        special = expand(m,s,True,False,w)
        arm = val()
        loc = {(*key,0):x for key,x in normal.items()}
        loc.update({(*key,1):-arm*x%P for key,x in special.items()})
        base = multiply(base,loc)
        chosen = expand(m,s,False,True,w) if j<Q else normal
        pinned = multiply(pinned,{(*key,0):x for key,x in chosen.items()})
        if j<Q:
            z = (-1)**m*J[m,0]
            for i in range(m):
                z *= J[i,i+1]
            for i in range(m+1,n):
                z *= U[i]
        else:
            z = 1
            for i in range(m,n):
                z *= U[i]
            for a,c in zip(A,b):
                expected = [(a*x+c*y)%P for x,y in zip(expected+[0],[0]+expected)]
        expected = [x*z%P for x in expected]
    for data in [base,pinned]:
        assert all(not x or q!=Q or k!=M or h>=tau
                   for (q,k,h,p),x in data.items())
    low = sum(base.get((Q,M,tau,j),0) for j in (0,1))%P
    assert low and pinned[Q,M,tau,0]==expected[tau]!=0
    print('verified order and signed leading values',tau,low,expected[tau])


if __name__=='__main__':
    lock_test(2,1)
    check()
