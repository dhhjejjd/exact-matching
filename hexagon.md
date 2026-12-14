# A coupled triple of cycle gains has a hexagonal spectrum

Let w be the red count on perfect matchings of a graph on 2r vertices.
Suppose every single alternating cycle flip, at every matching,
has absolute change in

    {0, a, b, a+b},    0 < a < b,    b != 2a.

The triangle relation a+b couples the two scales, so the independent
class construction in [factor.md](factor.md) need not separate them.
Here the coupling leaves just two extra boundary parameters.

## Six inequalities

Find a minimum A and a maximum B of w. Give oriented edges of the
perfect matching polytope the following labels for positive changes:

    a -> (1,0),   b -> (0,1),   a+b -> (1,1).

Negate for reverse steps and label zero by zero. On a triangle
with three distinct heights the only possible sum relation between
positive steps is a+b, by the exclusion of doubling. All boundary
label sums therefore vanish as in [faces.md](faces.md), including
on parallelograms. This gives a path-independent potential (x,y)
starting at (0,0) on A. Compute it by summing labels of disjoint
cycles from A. The corresponding height is w(A)+ax+by.
Both coordinates are minimized at A and maximized at B by the
independent flips on each difference cube.

Write (X,Y) for B's coordinates and set

    p = max(x-y),     q = max(y-x).

**Theorem.** The projected matchings are exactly the integer points

    0 <= x <= X,    0 <= y <= Y,    -q <= x-y <= p.

The hexagon may degenerate. Given matchings attaining p and q,
every point can be realized constructively in polynomial time.

**Proof.** Decompose from A to a maximizer of x-y. None of the
steps can be vertical, as omitting one would increase x-y.
There are exactly p horizontal steps. Taking any d of them
gives (d,0) for every 0 <= d <= p. From that matching to B all
steps are nonnegative. Take the diagonal steps and pair up as
many horizontal and vertical steps as possible. These give

    min(X-d,Y)

independent increments (1,1), each using one or two disjoint cycles.
Taking any t of these increments obtains (d+t,t). Exchanging the
coordinates covers negative differences. This proves sufficiency,
and necessity is immediate. In particular, no assumption about
the affine linearity of this potential was used.

## Finding the boundaries by narrow searches

Put u=max(X-Y,0) and v=max(Y-X,0). B and A certify the baseline
bounds p >= u and q >= v. For any j>=0 one can test p >= u+j
by pinning at most 2j edges:

* If X<=Y, test for the corner (j,0) using w-minima.
* If X>Y, test for (X,Y-j) using w-maxima.

Reject a corner outside the rectangle. Otherwise the theorem gives
the equivalence. Enumerate the indicated pins, one optimizer per
feasible prescription, and check its actual coordinates. For the
first corner, in any restriction by edges of a corner witness the
minimum has y=0 and x<=j. This is because each difference cycle
from a minimum towards the witness is nonnegative in both coordinates.
If the weight is too low, pin one or two more witness edges to
exclude all current minima by the tight nonnegativity or odd-cut
argument of [factor.md](factor.md), following
[El Maalouly, Haslebacher, Taubner and Wulf](https://arxiv.org/abs/2506.22619).
This raises x strictly. The second corner uses the reverse argument:
x stays X and y decreases strictly. Swap coordinates to find q.
Searching up to the first failure or the rectangle bound gives
the full projection in time

    N^O(1 + max(p-u,q-v)),

for input size N, without knowing the excesses in advance.
Each excess is at most min(X,Y). A successful corner suffices
as the difference maximizer in the construction for its truncated
range, whether or not the true boundary has been reached.

## A cutoff for red counts

Let g=gcd(a,b), m=a/g and n=b/g. If only scalar heights and their
witnesses are needed, stop both searches at j=m+n-1. Indeed if
x-y >= u+m+n replace (x,y) by (x-n,y+m). This preserves the weight.
The new x is nonnegative and y+m <= X-u-n <= Y. The difference
drops by m+n but stays at least u, so no other inequality fails.
Repeat until inside the cutoff. The opposite case is symmetric.
Thus the exponent can use the smaller of the excess bound and m+n.
For red counts bY<=r, so the smaller of min(X,Y) and m+n is at
most sqrt(2r). This is a structural bound, not an improvement
over known general subexponential time results.

The bound can be constant for unbounded coupled scales even when
both X and Y grow. For example take one three-option component of
heights 0,1,L+1 with L>=3 and many disjoint cycles of gain L+1.
Use internally disjoint paths of lengths 1,3,2L+1 between two
vertices for the component. Mark one odd-position edge on the
second path and all odd positions on the third red. A matching
takes odd positions on one path and even positions on the others.
Then X=Y grows, p=1 and q=0. A rainbow triangle forces 1,L,L+1
into the same class in factor.md.

## A second polynomial case

If x-y agrees on matching incidence vectors with an affine functional,
its coefficients need not be supplied. Obtain an affine basis of
the matching polytope by starting at A and optimizing a basis of the
orthogonal complement of the current difference span in both directions.
A differing value supplies a new independent point. If none differs,
the current affine hull contains every matching. Compute x-y on the
basis by cycle flips, interpolate an affine functional there and
maximize and minimize it by weighted matching. Rational Gaussian
elimination on binary vectors gives polynomial bit lengths. The
agreement promise makes these true optimizers. We have not proved
that such a functional always exists. Path independence alone is
not a proof of affine interpolation on all vertices.

## Checks

[hexagon.py](hexagon.py) uses [faces.py](faces.py) for direct enumeration.
It filters by the full flip promise before testing path labels,
compares the six inequalities with all projected points, constructs
each witness and checks corner forcing. It also exercises weighted
K4 products with different scales and both triangle orientations.
These finite checks do not test affine recovery or constitute formal
verification. The general polynomial complexity of finding the two
boundaries without extra assumptions remains unresolved here.
