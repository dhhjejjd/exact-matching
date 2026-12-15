# Optimal row shifts and static rank at shifted degree one

Use the generic marked inverse Tutte block on rows X and columns
Y from [flag.md](flag.md). Write W(z) for its column space, K
for the rational function field of the independent edge variables,
and r for ordinary rank. Define

    U(z) = diag(z^(-p_i)) W(z),    delta = min_p deg U(z),

with integer shifts p and primitive Plücker degree. Let h be the
rank of the original coefficient rows over K, or equivalently
the dimension of the smallest constant space containing W(z).

**Results.**

1. For arbitrary X,Y, an optimal shift is computable in deterministic
   polynomial time. The minimum is the maximum degree width of any
   single primitive Plücker coordinate.
2. If delta is at most one and some column basis J lies in X, the
   original static rank and a row basis are computable deterministically
   in polynomial time. In fact one gets the rank of every subset of
   the original rows. The unshifted degree need not be one.

The second assertion at zero already follows from diagonal motion.
We handle degree one by recovering the common subspace from a dual
inverse block, then counting dependencies along integer levels.
The results allow binary integer costs.

## Optimize the shifts

Choose an ordinary column basis J and use the nonzero complementary
minors M(I) of [flag.md](flag.md), indexed by row bases I. Let a(I)
and b(I) be their least and greatest marked degrees. Compute either
by weighted even factors on the specified row and column sets.
Write c for the common divisor width as computed in flag.md.
The shifted degree is

    max_I (b(I)-p(I)) + max_I (-a(I)+p(I)) - c,

where p(I) is the sum on I. Both b and -a are maximizing matroid
valuations. Indeed in a Plücker exchange identity the extremal
degree of a product on the left must be reached or exceeded by
some product on the right, also at the opposite end after inverting z.

By Murota's valuated matroid intersection
[optimality criterion](https://doi.org/10.1137/S0895480195279994)
and [algorithms](https://doi.org/10.1137/S0895480195280009),
maximize b(I)-a(I) on a common basis and split the weights so
that this basis optimizes both displayed maxima. This is the
diagonal assignment instance with two copies of the row ground
set. Concretely, for an optimal I solve the difference constraints

    b(I-i+x)-b(I) <= p_x-p_i <= a(I-i+x)-a(I)

over feasible exchanges. Weight splitting ensures feasibility.
Integer shortest-path potentials suffice. Local optimality implies
global optimality by the valuated exchange inequality. Thus

    delta = max_I (b(I)-a(I)) - c.

The common Laurent gcd removes exactly c from each coordinate
width. The formula does not require the polynomials themselves.

## A moving plane of degree one

Assume the optimized degree is one. The planes at zero and infinity
are obtained from the two coefficient vectors of a primitive
linear Plücker vector. They are distinct since the vector is
primitive. Their joint span has dimension r+1: it has at least
this dimension and the degree bound in [plucker.md](plucker.md)
gives at most this much. They therefore share an (r-1)-plane C.
Factoring its wedge from the two coefficients gives

    U(z) = col [ C, a + z b ],

where C also denotes any basis matrix, and a,b are independent
modulo C. The dual annihilator U(z)^perp likewise has degree one
by complementary coordinates. Its constant span is C^perp by
intersecting the planes. Projection to any coordinates has
primitive degree at most one for either family, even if rank
drops: the projected constant columns keep their span and at
most one moving column is added. Consequently its constant span
dimension equals projected ordinary rank plus projected degree.

For any row subset S, write c_S for rank C[S,:]. Then

    c_S = |S| - (|X|-r+1) + dim projection of C^perp onto X minus S.

This counts precisely the vectors of C^perp supported on S.
We next realize the last term using another inverse block.

## Dual graph for a nested basis

Assume J is contained in X. In the old graph let A denote the
marked skew matrix. The plane W is the projection to X of the
kernel of A[V minus J,V]. Hence W^perp consists of the restrictions
to X of A u with u_J=0 and (Au) outside X zero.

Add one leaf to each member of X, with fresh cost-zero edges of
diagonal weights D. Constrain all old rows and the leaf rows over
J to zero. For old unknowns u and leaf unknowns v this imposes

    u_J=0,    (Au) outside X zero,    (Au)_X + D v = 0.

The free input rows are the leaves over X minus J. The constrained
rows are independent. In a dependency the old multipliers vanish
on X by the leaf columns. The remaining old multipliers then
vanish by independence of the columns of A[V minus J,V minus X]
(from an invertible flag minor), and so do the leaf multipliers.

Border to an invertible skew matrix by adding nullity-many new
vertices adjacent with fresh cost-zero edges to the free input
rows only. This works as in [divisor.md](divisor.md), since the
old kernel injects on the free rows. Include all new rows among
the inputs. The constrained equations are unchanged, so the
inverse on all leaf outputs and these inputs realizes W^perp
up to a constant diagonal scaling. Shift the leaf rows by the
opposite p to get U^perp. New variables extend the field and
do not alter ranks. Thus [flag.md](flag.md) on the desired leaf
subset computes the last term of the formula for c_S, by taking
an ordinary column basis there and adding rank and degree.
The primal projection is handled identically with the original
graph and shift p.

## Returning to the original rank

For a requested subset of the rows, group its elements by p_i=j.
For each group S at level j compute

* h_S, the dimension of the projected constant span of U,
* c_S as above,
* a_S and b_S, ranks of the projections of the full fibers at
  zero and infinity, respectively.

The last two ranks are the maximum number of indices from S
in a basis attaining the global adjusted minimum or maximum,
respectively. Indeed these are exactly the bases of the endpoint
planes by the primitive Plücker coordinates. Use a secondary
objective counting omissions in S, with the integer primary
objective multiplied by |X|+1. Projecting a fiber and specializing
a projected family need not agree.

For static row relations one may use any rational column basis
of W. At level j its rows are those of

    [ z^j C, z^j a + z^(j+1) b ].

In the first block distinct levels are independent, contributing
the sum of c_S. The remaining rank is the sum-space dimension
of the images of the within-group relation spaces on C in the
last column. Each such image lives in the two slots j,j+1,
has dimension h_S-c_S and coordinate ranks a_S-c_S,b_S-c_S.
These data determine the following graph.

* A full two-dimensional image marks both slots. An axis marks
  its single slot. A zero image does nothing.
* A line with both coordinates nonzero joins the two slots.

Include only touched slots. Each component contributes its vertex
count if marked anywhere and one less otherwise. Indeed a
functional killing every line must propagate along the path by
nonzero ratios. There is one free scalar unless a marked vertex
forces it to zero. The graph has no cycles, regardless of gaps
or negative levels. Adding these contributions gives the exact
rank. This works unchanged on subsets because all projections
refer to the original plane. Greedy rank increases recover a basis.

The dual query can be skipped if either endpoint rank is less
than h_S: then c_S=a_S+b_S-h_S by the two-slot description.
When both equal h_S one must distinguish a zero image from a
line with both coordinates nonzero. Even without nesting these
two alternatives give bounds: the latter contributes one less
to the first block and adds at most one in the last column.
Use all lines for a lower bound and all zero images for an upper
bound. Equal bounds certify the rank.

## Checks and limits

On edges 01,05,02,04,12,13,23,24,34,45 color 05,13,45 blue
and all others red. For X={1,3,4,5} and J={1,5} the unshifted
degree is two. The shift (0,-1,-1,0) in this row order gives
optimal degree one and the original static rank is four.

[shiftone.py](shiftone.py) compares the chain formula with
independent signed deletion Pfaffians, including row restrictions.
For small tests it enumerates ordinary bases instead of using
valuated matroid intersection. The numerical LP backend from
[pencil.py](pencil.py) checks rational certificates. Neither the
runtime of this test implementation nor its finite checks are
a formal verification of the polynomial algorithm.

For arbitrary nonnested blocks the dual construction can fail
because an input outside X would require both its original
coordinate and its output to vanish. Larger shifted degrees
also need new arguments. General deterministic polynomial-time
Exact Matching remains unresolved here.
