"""Symbolic checks for Du v3 and the reciprocal example. Requires SymPy."""
from itertools import permutations, combinations
from sympy import Matrix, symbols, expand, gcd

z = symbols('lambda')
b = z+1
W = Matrix([[1,z,0,0],[0,0,z**2,z**3],[0,b,0,b**3],[1,0,b**2,0]])
support = [{i for i in range(4) if W[i,j]!=0} for j in range(4)]
assert support==[{0,3},{0,2},{1,3},{1,2}]
for i in (0,2):
    assert all(not {i,i+1}<=s for s in support)
for n in range(1,5):
    for cols in combinations(support,n):
        assert len(set.union(*cols))>=n
terms = {}
for pi in permutations(range(4)):
    sign = (-1)**sum(i>j for i,j in combinations(pi,2))
    term = sign
    for j,i in enumerate(pi):
        term *= W[i,j]
    if term:
        terms[pi]=term
assert terms=={(0,2,3,1):z**3*b**3,(3,0,1,2):-z**3*b**3}
assert W.det()==0 and W.rank()==W[:,:3].rank()==3
assert expand(W[:3,:3].det()+z**2*b)==0
assert all(W.extract(rows,range(4)).rank()==3 for rows in combinations(range(4),3))
print("Doubled terms",terms)

a,b,c = z,z+2,2*z+2
assert all(gcd(u,v)==1 for u,v in combinations([a,b,c],2))
X = Matrix([[1,a,a**2],[1,b,b**2],[0,c,c**2]])
assert all(X[i,i]!=0 for i in range(3)) and expand(X.det())==0
V = Matrix([[x**j for j in (0,1,3)] for x in (z+1,z,z+2)])
assert expand(V[1:,1:].det()-4*z*(z+1)*(z+2))==0 and expand(V.det())!=0
print("Distinct-base determinant",expand(X.det()),"monic minor",V[1:,1:].det().factor())

for p in [13]:
    for t in range(8,p):
        lab = [pow(t-i,-1,p) for i in range(8)]
        costs = [sum(lab[i]*lab[4+j] for j,i in enumerate(pi)) for pi in terms]
        assert costs[0]!=costs[1]
        assert ((costs[0]-costs[1])%p==0)==(t==11)
        print(t,costs)

