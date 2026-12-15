"""Small exact regressions for mask.md, standard Python 3.10+. Run without -O."""
from collections import Counter
from itertools import combinations, product
from math import comb, gcd


def bad_count(prefix,m,M,gap):
    """Sum of bad-event counts over all prefix extensions, by convolution."""
    t = m-len(prefix)
    D = range(M,2*M)
    score = 0
    for bits in product(range(2),repeat=m):
        c = [x-int(i<m//2) for i,x in enumerate(bits)]
        if not any(c):
            continue
        h = Counter({sum(x*y for x,y in zip(prefix,c)):1})
        for z in c[len(prefix):]:
            g = Counter()
            for v,f in h.items():
                for a in D:
                    g[v+z*a] += f
            h = g
        score += sum(f for v,f in h.items() if abs(v)<=gap)
    for q in range(2,2*M+1):
        for p in range(1,q):
            if gcd(p,q)>1:
                continue
            def hit(a):
                return 1000*min((p*a)%q,(-p*a)%q)<=q
            fixed = sum(map(hit,prefix))
            good = sum(map(hit,D))
            score += sum(comb(t,i)*good**i*(M-good)**(t-i)
                         for i in range(t+1) if 100*(fixed+i)>=99*m)
    return score


def brute(a,gap,M=4):
    sums = [0]
    for x in a:
        sums += [v+x for v in sums]
    b = sum(a[:len(a)//2])
    ans = sum(abs(x-b)<=gap for x in sums)-1
    for q in range(2,2*M+1):
        for p in range(1,q):
            if gcd(p,q)==1:
                hits = sum(1000*min(abs(p*x-q*j) for j in range(x+1))<=q for x in a)
                ans += 100*hits>=99*len(a)
    return ans


def graph(n,colors,L):
    """Construct the weighted graph before odd subdivision."""
    E = {e:colors.get(e,n+1) for e in combinations(range(n),2)}
    h = n
    E[h,h+1] = 0
    E[0,h] = E[1,h+1] = n+1
    v = h+2
    for a in L:
        E[h,v] = E[h+1,v+a] = n+1
        for i in range(a):
            E[v+i,v+a+i] = 0
            E[v+i,v+a+(i+1)%a] = 1
        v += 2*a
    return E


def matchings(E):
    adj = {}
    for x,y in E:
        adj.setdefault(x,set()).add(y)
        adj.setdefault(y,set()).add(x)
    def rec(free):
        if not free:
            yield ()
            return
        x = min(free,key=lambda v: (len(adj[v]&free),v))
        for y in adj[x]&free:
            e = min(x,y),max(x,y)
            for M in rec(free-{x,y}):
                yield (e,)+M
    yield from rec(set(adj))


def expand(E):
    G = {}
    u = max(max(e) for e in E)+1
    for (x,y),c in E.items():
        t = max(0,2*c-2)
        path = [x]+list(range(u,u+t))+[y]
        for i,(a,b) in enumerate(zip(path,path[1:])):
            G[min(a,b),max(a,b)] = int(c>0 and i%2==0)
        u += t
    return G


def check():
    for pref in [(),(4,),(5,6),(6,7,4)]:
        assert bad_count(pref,4,4,1)==sum(brute(pref+a,1)
                                          for a in product(range(4,8),repeat=4-len(pref)))
    # A small isolated planted word only. No distance-spread promise here.
    L = [3,4,29,31]
    for colors in [{},{(0,1):1,(2,3):1,(0,3):0,(1,2):0},
                   {e:int(0 in e) for e in combinations(range(4),2)}]:
        G = graph(4,colors,L)
        spectra = []
        for E in (G,expand(G)):
            seen = Counter()
            vals = Counter()
            for mat in matchings(E):
                seen.update(mat)
                vals[sum(E[e] for e in mat)] += 1
            assert set(seen)==set(E) and max(seen.values())<sum(vals.values())
            spectra.append(vals)
        assert spectra[0]==spectra[1]
        expected = Counter(colors[e]+colors[f] for e,f in combinations(colors,2)
                           if len(set(e+f))==4)
        assert all(spectra[0][7+j]==expected[j] for j in range(3))
        print('band', [spectra[0][7+j] for j in range(3)])
    print('conditional counts and graph tests passed')


if __name__=='__main__':
    check()

