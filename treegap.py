"""Independent checks for treegap.md. Python 3 and NetworkX."""
from collections import Counter, defaultdict
from random import Random
import networkx as nx

def matrix(G):
    n = len(G)
    edges = list(G.edges())
    index = {frozenset(e): n+1+k for k,e in enumerate(edges)}
    rows = []
    for high in (False, True):
        for i in range(n):
            row = {1+i if high else 0: (i,i)}
            for j in G[i]:
                row[index[frozenset((i,j))] if high else j+1] = (i,j)
            rows.append(row)
    return rows

def predict(G, low, high):
    n = len(G)
    B = nx.Graph()
    B.add_edges_from((i,n+j) for i in low for j in G[i])
    r = len(nx.max_weight_matching(B,maxcardinality=True))
    omit = set()
    for vertices in nx.connected_components(G):
        T = G.subgraph(vertices)
        if vertices <= low & high and nx.is_tree(T) and 2*len(nx.max_weight_matching(T,maxcardinality=True)) == len(T):
            omit.add(n+min(vertices))
    return r + int(r<len(low)) + len(high) - len(omit), omit

def rank(rows, weights, p=1000000007):
    pivots = {}
    for row in rows:
        v = {j:weights[x] for j,x in row.items()}
        while v:
            j = min(v)
            if j not in pivots:
                inv = pow(v[j],-1,p)
                pivots[j] = {k:x*inv%p for k,x in v.items()}
                break
            f = v[j]
            for k,x in pivots[j].items():
                y = (v.get(k,0)-f*x)%p
                if y:
                    v[k] = y
                else:
                    v.pop(k,None)
    return len(pivots)

def path_check(n):
    rows = matrix(nx.path_graph(n))
    terms = defaultdict(list)
    used = set()
    def visit(cols, mon, sign):
        i = len(cols)
        if i == len(rows):
            used.update(enumerate(cols))
            terms[tuple(sorted(mon))].append((sign,Counter(mon[n:])))
            return
        for j,x in rows[i].items():
            if j not in cols:
                visit(cols+[j],mon+[x],sign*(-1)**sum(k>j for k in cols))
    visit([],[],1)
    assert len(used) == sum(map(len,rows))
    directions = set()
    for pair in terms.values():
        assert len(pair)==2
        (s,a),(t,b) = pair
        assert s == -t
        v = tuple(a[x]-b[x] for x in sorted(a.keys()|b.keys()) if a[x]!=b[x])
        assert v and set(v)=={-1,1}
        directions.add(min(tuple(sorted((a-b).items())),tuple(sorted((b-a).items()))))
    assert len(directions)==len(terms)==(n//2)*(n//2+1)//2
    print('path',n,'terms',2*len(terms),'directions',len(directions))

if __name__ == '__main__':
    rng = Random(1701)
    graphs = [g for g in nx.graph_atlas_g() if len(g)]
    for g in graphs:
        rows = matrix(g)
        w = {x:rng.randrange(1,1000000007) for row in rows for x in row.values()}
        for trial in range(5):
            low,high = [{i for i in g if not trial or rng.randrange(2)} for _ in range(2)]
            target,omit = predict(g,low,high)
            chosen = low | {len(g)+i for i in high}
            assert rank([rows[i] for i in chosen],w)==target
            assert rank([rows[i] for i in chosen-omit],w)==target
    print('modular checks',len(graphs))
    for n in range(2,13,2):
        path_check(n)
