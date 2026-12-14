"""Finite checks for necklace.md. Requires Python 3 and NetworkX 3."""
from itertools import product,combinations
import networkx as nx


def gain(cycle,port,single):
    t = 0
    for i,v in enumerate(cycle):
        if v in single:
            t -= 1
        else:
            t += port[v,cycle[i-1]]==port[v,cycle[(i+1)%len(cycle)]]
    return t


def sign(u,v,port):
    return 1 ^ port[u,v] ^ port[v,u]


def check_routes():
    # Three triangles joined by links. In each, use the direct edge or
    # the detour. Enumerate switch-node port choices and singletons.
    n = 9
    links = [(3*i+1,(3*i+3)%n) for i in range(3)]
    edges = links+[(3*i+a,3*i+b) for i in range(3)
                   for a,b in ((0,1),(0,2),(1,2))]
    checked = 0
    for bits in product((0,1),repeat=9):
        port = {(x,y):0 for u,v in edges for x,y in ((u,v),(v,u))}
        for i in range(3):
            a = 3*i
            port[a,a+1] = port[a,a+2] = bits[a]
            port[a+1,a] = bits[a+1]
            port[a+1,a+2] = bits[a+1]^bits[a+2]
            port[a+2,a] = bits[a+2]
        for single in (set(),{2,5,8}):
            if any(port[v,z] for v,z in port if v in single):
                continue
            vals = []
            for choices in product((0,1),repeat=3):
                C = []
                for i,b in enumerate(choices):
                    a = 3*i
                    C.extend([a,a+2,a+1] if b else [a,a+1])
                g = gain(C,port,single)
                assert g%2==sum(sign(v,C[i-1],port) for i,v in enumerate(C))%2
                vals.append(g)
            assert max(vals)-min(vals)>=3
            checked += 1
    print('triangle port patterns',checked)


def small():
    # Verify signed balance versus bipartiteness after expanding pairs.
    tested = 0
    for single in (set(),{3},{2,3}):
        E = list(combinations(range(4),2))
        options = [[(a,b) for a in range(1 if u in single else 2)
                    for b in range(1 if v in single else 2)] for u,v in E]
        for config in product(*options):
            port = {}
            H = nx.Graph()
            for i in set(range(4))-single:
                H.add_edge((i,0),(i,1))
            for (u,v),(a,b) in zip(E,config):
                port[u,v],port[v,u] = a,b
                H.add_edge((u,a),(v,b))
            p = [0]+[sign(0,i,port) for i in (1,2,3)]
            assert nx.is_bipartite(H)==all(p[u]^p[v]==sign(u,v,port) for u,v in E)
            tested += 1
    print('expanded K4 patterns',tested)


def family(r,w):
    K = nx.Graph()
    for i in range(2*r):
        K.add_edges_from(product(range(i*w,(i+1)*w),range((i+1)*w,(i+2)*w)))
    K.add_edge(0,2*r*w)
    assert K.number_of_edges()==2*r*w*w+1
    assert 2*K.number_of_edges()>=264*len(K)
    assert w>=6
    assert not nx.is_bipartite(K)
    # Remove the special edge and check endpoint distance.
    K.remove_edge(0,2*r*w)
    assert nx.is_bipartite(K)
    assert nx.shortest_path_length(K,0,2*r*w)==2*r
    print('layers',2*r+1,'width',w,'h',r*w,'odd gap',2*r+1)


if __name__=='__main__':
    check_routes()
    small()
    family(3,160)
    family(7,160)
