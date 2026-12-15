"""Local signed checks for widthbarrier.md. Python 3.10+ and SymPy."""
from itertools import product
from collections import Counter
from sympy import Matrix, zeros, symbols


def patterns(labels=()):
    if len(labels)==4:
        yield labels
    else:
        for x in range(max(labels,default=-1)+2):
            yield from patterns(labels+(x,))


def dim(blocks):
    if not blocks:
        return 0
    return (Matrix.hstack(*blocks).rank()+Matrix.vstack(*blocks).rank())


def local():
    counts = Counter()
    for labels in patterns():
        for signs in product((-1,1),repeat=4):
            a,b,c,d = signs
            if a*d!=b*c:
                continue
            for part in product((0,1),repeat=max(labels)+1):
                if len(set(part))<2:
                    continue
                groups = [zeros(2) for _ in part]
                for j,i in enumerate(labels):
                    groups[i][j//2,j%2] = signs[j]
                X = symbols('x:'+str(len(part)))
                M = sum((x*A for x,A in zip(X,groups)),zeros(2))
                if M.det().expand()==0:
                    counts['cancel'] += 1
                else:
                    size = sum(dim([A for A,h in zip(groups,part) if h==k])
                               for k in (0,1))
                    assert size>=5
                    counts[size] += 1
    assert counts['cancel'] and counts[5]
    print('split singular scalar rectangles',dict(counts))


def padded():
    # Two active rectangles plus four all-red rows. Variables recur
    # across active rectangles and across the dense lower blocks.
    from random import Random
    rng = Random(732)
    y = symbols('y')
    tally = Counter()
    for trial in range(24):
        X = [zeros(8) for _ in range(4)]
        for i,j in product(range(8),repeat=2):
            if i<4 and i//2==j//2:
                g = 2*(i%2)+j%2
            elif i>=4 and j>=4:
                g = int(i==j)
            else:
                g = rng.randrange(4)
            X[g][i,j] = 1 if i>=4 or i//2==j//2 else y
        # The trailing pencil has diagonal x1 and off-diagonal x0.
        # Values 1,2,3,5 make both it and each active block invertible.
        Z = [A.subs(y,0) for A in X]
        assert sum((u*A for u,A in zip([1,2,3,5],Z)),zeros(8)).det()!=0
        P = rng.choice([(0,),(0,1),(0,2),(0,3)])
        width0 = sum(dim([A for i,A in enumerate(Z) if (i in P)==bit])
                     for bit in (True,False))-16
        assert width0>=2
        tally[width0] += 1
    print('padded cut checks',dict(tally))


if __name__=='__main__':
    local()
    padded()
