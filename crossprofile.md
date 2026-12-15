# Exact Matching by intersecting projections from both sides

For a perfect matching with w red edges we want w=k. A projection
on a few endpoint counts may have many values below k and many
above k. Only values occurring **on both sides** can conceal a
solution from minimum and maximum cost tests. We compress that
intersection anew after each join. Its dimension can decrease.

This uses the endpoint types of [NickGuAI](https://github.com/NickGuAI/deterministic-exact-matching/blob/8d959bfed8ed1531edefcb7fa4448e12737ad4f9/research/counts/theory.md)
and [fermionoid](https://github.com/fermionoid/deterministic-exact-matching/blob/0a2ea659187586d71b8c9420281ac85e067d39e9/research/profiles.md)
and the degree formulation of [budgetprofile.md](budgetprofile.md).
The new parameter can vanish even when both one-sided affine
dimensions are maximal and no small set of coordinates separates
the two sides. Such a family at the half target is given below.

## Parameters and result

Use a loopless undirected graph with arbitrary blue edges. Red
edges between distinct u,v are precisely those admitting u in
S_i and v in S_j with ij in an undirected type graph J. Type
loops, overlapping sets and parallel color choices are allowed.
One can always use singleton types. Assign every red matching
edge to a compatible pair of types and count its two endpoints
there. A profile y has one entry per type and total 2w. Allow
all assignments.

For a set I of types define C(I) by

    C(I) = projection_I {profiles with w < k}
           intersect projection_I {profiles with w > k}.

Call these the strict common profiles. The two matchings and
their assignments can differ. Write W(I) for the analogous weak
intersection using <= and >=. These are intersections of actual
finite projections, taken before any affine hull.

Supply a binary tree with the types as leaves. Let b be the
largest rational affine dimension of C(I) over its **internal**
nodes, where I consists of the leaves below the node. Let p be
the largest cardinality there. Single leaves can always be
enumerated directly. For a linear order measure b and p on all
nonempty prefixes, including the first singleton, and add one
coordinate at a time. Count empty sets and empty maxima as
dimension zero, and increase p to one if necessary.

**Theorem.** Exact Matching decision and witness recovery take
deterministic time f(b) poly(input), or alternatively poly(p,input).
Neither parameter value is required. For types of size at most
s, the second bound is (s+1)^O(b) poly(input). If some order has
b=0, a polynomial-time greedy algorithm suffices without the order.

Every C(I) is contained in the projection of each one-sided
budget set. Thus b is at most the smaller of their affine
dimensions on every tree. Removing boundary solutions from the
parameter matters even for yes instances. At a minimum target,
for instance, there may be many independent profiles attaining k.

## 1. Keeping a boundary witness

For an integer prescription t on I compute the minimum and
maximum red counts l(t),u(t) of its assigned completions, if
any. Use the expansion of budgetprofile.md, reversing the
objective for the maximum. If either endpoint equals k, output
that matching immediately. Otherwise a weakly common t must be
strictly common. No interpolation between the endpoints is used.

For the list algorithm, process leaves by trying every count
from zero through the size of the type. At a join try the
Cartesian product of the two retained lists. Recompute both
extrema for the entire prescription and apply the boundary
test. Retain precisely the strict values. If an exact matching
exists and has not already been recovered, its restriction has
survived every processed node. This holds by induction since
it certifies weak membership at each test. At the full set of
types both extrema are forced by the total, so there is no
strict value. This proves the decision rule. An empty list at
any node permits immediate rejection after the boundary tests.

There are at most max(p,n+1)^2 pairs per join on n vertices.
Pivot coordinates inject
an affine space of dimension b into b coordinates, so p is at
most (s+1)^b. With no types, test an ordinary matching directly.

## 2. Learning only the affine spaces

Instead of storing a whole list, store an affine basis of actual
profiles. Unless a solution has already been returned, the
invariant is that the space contains **all** of W(I) and is
spanned by points of C(I). A basis for this space need not
itself represent all feasible integer values.

At a join take the product F of the two child spaces. For a leaf
use the full line as input to learning. All of W(I) lies in F by restriction. We
will query whether W(I) has a point in F satisfying additional
rational linear constraints, obtaining one if so. First find
any such point, rejecting on failure. Apply the boundary test.
Then test for a point outside the current sample affine hull by
taking its defining equations one by one and trying both strict
directions. Clear denominators and use integrality. Run the
boundary test on every returned point before inserting it.
Every insertion increases dimension and comes from C(I).
Failure in all directions proves the invariant. At the root
any returned point is a solution after expansion.

In particular the space **before** learning a node has dimension
at most 2 max(1,b), allowing one dimension per leaf child.
The argument bounds the work even if the weak
set is very large because the first boundary witness stops the
algorithm. For an order one can use the old space times the
full new line, of dimension at most b+1.

### The two-sided query

Let r be the dimension of F. Parameterize all integer points in
F as t=a+Bz with z in Z^r. For a space given by an integral point
a and integer difference columns D, use a Smith decomposition
UDV with the nonzero diagonal first. Take as B the first r
columns of U inverse. This works since U takes the **rational
span** to the first r coordinate space and is unimodular.
Using the original sample differences as a lattice basis could
lose intermediate integer points. Products use separate bases.
See [Kannan and Bachem](https://doi.org/10.1137/0208040) for
polynomial bit complexity including the multipliers.

Use two independent copies of the partial degree formulation.
In each copy original vertices have degree one and each tracked
type i has two nodes L_i,R_i both of degree t_i. Edges to L_i
choose original endpoints in S_i. Red pairs use R nodes for
tracked ends and original vertices for ends assigned untracked
types. Blue edges stay unchanged. The red cost is charged once
per red pair. Impose cost at most k on the first copy and at
least k on the second. **Only the degree parameters are shared.**

Split z into its 2^r parity classes. In each class the parity of
every degree in both copies is fixed. Use nonnegative real edge
amounts, the degree equations and all cuts of capacity at least
one for shores of odd degree sum. Add the prescription bounds
and any query constraints. For integer z the two cost tests
are exact. Without the cost rows the two systems at those
demands are separately integral perfect b-matching polytopes.
Minimize in the first and maximize in the second. The two
integral answers certify weak membership. A single fractional
cost equality in one copy would not justify this conclusion.

For completeness, the algorithmic facts used here are the
odd-cut separation and fixed-dimensional integer search in
[budgetprofile.md, Section 1](budgetprofile.md). Each copy has
polynomial separation by a Gomory-Hu tree for its fixed set of
odd-demand vertices. Any linear objective in z and any linear
section can be handled by the extended LP. The bounded projection
to the r integer variables thus supports the same simplex and
lattice recursion, in f(r) poly(input) time. Its boundedness
follows from injectivity of B and the count bounds. Recompute
sample equations from actual integer profiles of entries at most
the vertex count, so bit lengths do not accumulate up the tree.
This completes the affine algorithm.

## 3. Free steps without knowing an order

In a prefix search with processed set I, a new type j is free
if on C(I union {j}) its coordinate is an affine function of
the I coordinates. This holds also for an empty set. The same
function works after any further restrictions by projection.
Thus moving a free step earlier cannot increase the maximum
prefix dimension. Each intervening prefix gains only a dependent
coordinate on a possibly smaller set.

For width zero start with the empty prescription and test the
ordinary extrema. While the current strict list is a singleton,
try each remaining type in turn at all its possible counts. A
boundary witness finishes immediately. An empty list rejects.
Take any singleton extension if possible. If an order of width
zero exists, one is available by moving previous free steps to
the front of that order. This uses O(1 + t^2(n+1)) pairs of
ordinary weighted matching calls for t types and n vertices.
If no free extension is found, this alone does not reject.
The implementation then continues with an explicit list.

## 4. A separation at exactly half the matching size

Fix m >= 2 and s congruent to 1 modulo 4 with s >= 5. Choose m
lengths b_i each two or three, including both. Write

    S = sum b_i,      H = (s-1)S+1,
    D = (s-2)mH-sS+4, r = (s+1)/2.

Use the chains of budgetprofile.md. There is one guard chain of
length D, m long chains of length H and m short chains of lengths
b_i. A length l chain consists of l disjoint red complete bipartite
graphs with shores of size s. Connect each right shore to the
next left shore by a complete blue bipartite graph. Each last
right shore is a blue clique. All first left shores together
form one blue clique. There are no other edges.

The graph stays connected after fewer than s vertex deletions,
since every shore remains nonempty. Take the red twin classes,
precisely the individual shores. On a chain the number of chosen
red edges in each block is constant by the intervening blue
links and odd by the terminal clique. All odd choices between
one and s are independently possible. Fill the blue links and
complete each remaining even clique. Every type on one chain
therefore records the same choice.

Write g,x_i,y_i for these choices on the guard, long and short
chains. On n=2s(D+mH+S) vertices the cost and target are

    w = Dg + H sum x_i + sum b_i y_i,
    k = rD + mH + sS - 2 = n/4.

If g <= r-2, even maximizing all other choices gives w < k.
If g >= r+2, even minimizing them gives w > k. Indeed
2D > (s-1)mH+2 and 2D > (s-1)S-2 by the definitions.
When g=r, any long choice above one already gives w > k
since 2H > (s-1)S. When all long choices are one the maximum
is k+2 and any decrease costs at least four. Thus k is missing.
Both k-2 and k+2 occur using a length-two short chain, and
the step sizes four and six pass the gcd test even after the
guard and long choices are fixed.

Both strict sides have full profile dimension 2m+1. At g=1
and g=s respectively every other choice is free, and both
sides also have witnesses with g=r. Every edge occurs on both
sides. For a lower witness use choices one everywhere. For an
upper witness use g=r and all other choices three. In both
cases at least two vertices per shore remain for blue edges,
so any requested blue edge can be reserved, including one in
the large clique. Any requested red edge can be selected.

Now process one guard type first, then one type per long chain,
then one per short chain. Only g=r can be common. The lower
matching forces all queried long choices to one. Once all are
fixed the upper matching forces every queried short choice to
s. Hence the strict sets are singletons until they become empty.
All remaining duplicate coordinates can be left to the end.
This gives width zero. Conversely taking all nonguard chains
first gives dimension 2m, since the guard can independently
put any such profile on either side.

In fact any projection missing a chain has a strict common value.

* If the guard is missing use g=1 and g=s with identical other
  choices.
* If a long chain is missing use g=r and all other choices one,
  raising just that long chain from one to three.
* If a short chain is missing use g=r, all long choices one,
  all short choices s, then reduce just the omitted one by two.

Thus the smallest empty projection needs exactly 2m+1 types.
This lower bound also holds for prescriptions of agreement on
up to 2m individual edge indicators or on the partners of up
to 2m specified vertices. Use internal pairings within each
first shore in the large clique. Cross-chain blue edges are
then absent in both matchings, and all other choices can be
made identical outside an untouched chain.

## Limitations and reproduction

The dimension need not be small. On m independent squares with
opposite edges red, take m odd and k=m. Use singleton types.
In any order when floor(m/2) squares have been touched, all
binary choices on those squares occur on both sides by completing
the untouched ones at either extreme. This gives linear prefix
dimension. The algorithm has no general polynomial guarantee.

Run `python crossprofile.py` with budgetprofile.py, NetworkX 3.x
and SymPy. It implements the exact list algorithm with a supplied
tree or greedy order. It compares both with direct enumeration
on 121 graphs, including overlapping types, red loops in the
type graph and parallel color choices. It also tests the chain
count model separately at four parameter pairs. Those checks
enumerate parameter vectors rather than matchings of the large
graphs. The general affine LP and lattice search are proved by
hand, not implemented here. There is no proof-assistant check.

