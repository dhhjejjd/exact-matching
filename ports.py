"""Brute-force checks for ports.md. Python 3, no external packages."""
from itertools import product


def instance(m,k):
    assert m>=3 and m%2 and k>=3
    n = 2*m*k
    edges,red,A,B,links = [],set(),set(),set(),set()
    def add(x,y):
        edges.append((x,y))
        return len(edges)-1
    for j in range(m):
        s = 2*j*k
        for i in range(2*k):
            e = add(s+i,s+(i+1)%(2*k))
            (A if i%2==0 else B).add(e)
            if i in (1,2*k-1):
                red.add(e)
        links.add(add(s+2,(s+2*k)%(2*m*k)))
        for i in range(1,k):
            path = [s+2*i-1,n,n+1,n+2,n+3,s+min(2*i+2,2*k-1)]
            n += 4
            for h,(u,v) in enumerate(zip(path,path[1:])):
                e = add(u,v)
                if h%2:
                    A.add(e)
                    B.add(e)
                else:
                    links.add(e)
                if (i,h)==(1,0):
                    red.add(e)
    return n,edges,red,A,B,links


def matchings(n,edges):
    adj = [[] for _ in range(n)]
    for i,(a,b) in enumerate(edges):
        assert a!=b
        adj[a].append((b,i))
        adj[b].append((a,i))
    def rec(U,F):
        if not U:
            yield F
            return
        a = min(U,key=lambda x:sum(y in U for y,_ in adj[x]))
        for b,i in adj[a]:
            if b in U:
                yield from rec(U-{a,b},F|{i})
    yield from rec(set(range(n)),set())


def check(m,k):
    n,E,R,A,B,L = instance(m,k)
    assert len(set(map(frozenset,E)))==len(E)
    assert max(sum(x in e for e in E) for x in range(n))==3
    M = list(matchings(n,E))
    assert set.union(*M)==set(range(len(E)))
    assert {len(F&R) for F in M}==set(range(0,2*m+1,2))|{m}
    assert [F for F in M if not F&R]==[A]
    top = [F for F in M if len(F&R)==2*m]
    assert [F for F in top if len(F-A)<=m*k]==[B]
    assert [F for F in M if len(F&R)%2]==[L]
    for T in top:
        adj = {}
        for i in T^A:
            u,v = E[i]
            adj.setdefault(u,set()).add(v)
            adj.setdefault(v,set()).add(u)
        ports = [v for i in L-(A|T) for v in E[i]]
        sizes = []
        while adj:
            todo = {next(iter(adj))}
            C = set()
            while todo:
                u = todo.pop()
                C.add(u)
                todo.update(adj.pop(u)-C)
            sizes.append(sum(x in C for x in ports))
        assert len(sizes)==m and min(sizes)>=4-2*(k%2)
        if T==B:
            assert min(sizes)==2*k
    # Rebuild every partially contracted quotient independently.
    for mask in product((0,1),repeat=m):
        def port(x):
            j,t = divmod(x,2*k)
            if j>=m or mask[j]:
                return x
            return j*2*k+t%2
        Q = [(port(x),port(y)) for x,y in E]
        keep = [i for i,(x,y) in enumerate(E)
                if i not in B-A or mask[x//(2*k)]]
        ids = {x:i for i,x in enumerate(sorted({port(v) for v in range(n)}))}
        graph = [(ids[Q[i][0]],ids[Q[i][1]]) for i in keep]
        # Keep just one default per contracted block.
        use = [h for h,i in enumerate(keep) if i not in A-B or
               mask[E[i][0]//(2*k)] or E[i][0]%(2*k)==0]
        # Reduced labels via potentials on 2,...,2k-1 in each cycle.
        pot = lambda x: int(x<2*m*k and x%(2*k)>=2)
        odd = {h for h,g in enumerate(use) for i in [keep[g]]
               if (int(i in R)+sum(map(pot,E[i])))%2}
        count = sum(len(F&odd)%2 for F in matchings(len(ids),[graph[g] for g in use]))
        assert count==int(all(mask))
    print(m,k,len(M),"matchings,",2**m,"quotients passed")


if __name__=="__main__":
    for args in [(3,3),(3,4),(3,5),(3,6),(5,3),(5,4)]:
        check(*args)
