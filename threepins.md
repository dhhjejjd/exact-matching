# Three projective directions for marked matching edges

Consider a graph H of unmarked edges, with deficiency
r = |V| - 2 nu(H) = 2p > 0. Choose one marked edge from
each of p lists and complete with unmarked edges.
We want to shorten each list while preserving feasibility
against **every fixed choice from all the other lists**.

**Theorem.** Under the t-class condition below, put

    d = ceil(t/3),     B = binom(r,2).

There is a deterministic reduction to at most binom(B+d-1,d)
edges per list in (5d)^O(rd) times polynomial work.
For t <= 3 this attains the sharp B bound, even when two or
three different parallel classes obstruct replacement. No
linear representation is supplied or computed numerically.

The t-class condition means that for each completable choice
of the other p-1 edges, at most t nonloop parallel classes
of the rank-two exposure quotient contain a pair from the list.
Take t at least one. The cycle condition of
[repairpairs.md, Section 2](repairpairs.md#2-distinct-bad-classes-give-disjoint-odd-cycles)
suffices. In particular one can take t=3 if no four
vertex-disjoint odd cycles, each using just one mark of this
list, have the property that deleting any two leaves a
perfect matching with p-1 marks. The older one-class restriction
is unnecessary. The same sharpness example works: on 2p
vertices with H empty, other slots can force any single pair.

The reduction only uses the promise in proving preservation.
It extends to the exceptional-edge enumeration above deficiency
in [repairpairs.md](repairpairs.md), with the cycle bound there.
We have no bound on t in arbitrary graphs. The main new ingredient
is a deterministic test for two output vectors to be independent
in a constrained symbolic kernel.

## 1. The representation and allowed directions

Use the Gallai–Edmonds presentation of [repairpairs.md](repairpairs.md).
One column per factor-critical component of exposable vertices,
one row per outside neighbor, one independent variable per
incidence. Denote the resulting full-row-rank matrix by A and
work over its rational function field over Q. The scalar kernel
has dimension r. Its coordinate functionals represent the
exposure matroid, with a parallel copy for each vertex of the
component and loops elsewhere. Ignore marked pairs involving
loops or contained in a component.

A map of this representation to a plane is specified by vectors
h_v with two coordinates, one per column, satisfying

    sum_v A_iv h_v = 0                    for all rows i.        (1)

The two coordinate lists belong to the scalar kernel. At a column
we may prescribe a subspace P_v: the full plane, zero, or one
of a fixed set of rational lines through zero. Let S be the
space of solutions of (1) with h_v in P_v.

**Linear queries.** Compute dim S by substituting a basis
matrix of P_v at column v in (1). Pad with zero columns to
width two. Every block is a fixed two-by-two matrix times
one independent variable, or zero. Apply
[Hirai and Iwamasa, Theorem 1.1, v3](https://arxiv.org/pdf/2004.10443#page=2).
Subtract rank from the sum of the actual domain dimensions.
The empty-row case is immediate. Intersecting any one P_v
with zero or a specified line and testing for a dimension
drop tells whether all solutions already obey that restriction.

**Nonlinear query.** We need to decide whether some solution
has det(h_x,h_y) nonzero. Compute T, the columns not forced
to zero, using the linear queries. The exact failure conditions are:

1. x or y is outside T.
2. Both are forced onto the same one of the specified lines.
3. The scalar kernel of A restricted to columns T has dependent
   coordinate functionals at x,y.

For the last test the image dimension is the nullity on T minus
the nullity on T minus the two columns. Compute scalar ranks
by bipartite matching: different permutations have distinct
monomials. The test uses **all** generically supported columns,
including columns unmentioned in the query.

## 2. Why these conditions suffice

The three failures are immediate obstructions. Conversely suppose
the determinant vanishes identically. Take a generic h in S
by combining a basis with further independent coefficients.
A linear constraint holding at this h holds throughout S.
If the first two obstructions fail, x and y have a common
direction D that is not one of the prescribed lines.
Let C be the set of all supported columns in this direction.
Every column in C has unrestricted plane domain. Write
h_v=c_v a there, a nonzero vector spanning D.

If the scalar test also passes, choose a scalar kernel vector
u on T with u_x c_y different from u_y c_x. Choose a transverse
vector b. On C alone change h_v to

    h_v + epsilon u_v b.

Rows seeing only C among supported columns remain balanced
because u is a scalar kernel vector. Rows missing C are unchanged.
In each other row take two neighbors whose original vectors
are independent. Adjust just the two corresponding incidence
variables to restore (1). This is an invertible two-by-two
solve over rational functions of epsilon, regular at zero
and returning the initial entries there. Each incidence has
its own variable. All domain constraints are intact, while
the new determinant at x,y has nonzero linear term.

To see the contradiction precisely, fix a nonzero maximal
minor of the original block system. On its nonvanishing set
the system has constant rank, since larger minors vanish as
polynomials. Solving for the pivot coordinates gives a kernel
parametrization with only powers of that minor in denominators.
The assumed determinant identity is a polynomial identity in
the free coordinates after clearing these denominators.
It therefore still holds on the perturbed system, where the
minor has nonzero constant term. This proves the query.

## 3. Searching for a separating product

Scan one list. At each candidate xy, consider d independent
copies of the constraint state, initially unrestricted.
Reject a search branch if in any copy xy fails the nonlinear
query. If every previously retained pair fails the query in
at least one copy, the branch succeeds. Otherwise take an
earlier pair uv that passes in every copy. Choose one copy
and one of the following five restrictions:

* set h_u or h_v to zero,
* put both on one of the three lines through (1,0), (0,1),
  (1,1).

Intersect with existing domains. Explore all 5d choices.
Every child strictly reduces total solution dimension, since
the selected copy previously allowed independent outputs at
u,v. The initial dimension is 2rd. Retain xy precisely on
some successful branch.

At a successful leaf choose one solution per copy separating
xy. Each gives a linear functional on exterior squares by
taking the two-by-two determinant. Their product vanishes
on all earlier retained wedges and is nonzero on the new
wedge. These homogeneous degree-d polynomials on B variables
have dimension binom(B+d-1,d), proving the bound.

For preservation fix the other slots in a genuine completion.
Their endpoints are independent and quotienting by their
span gives a plane. A pair works exactly when its quotient
vectors are independent. Every failing pair touches a loop
or has a common direction belonging to one of at most t
bad classes. Partition those directions into groups of at
most three. For each group change plane coordinates in a
separate copy to send its directions to the prescribed lines.
Indeed take two directions as axes and rescale to send the
third to the diagonal. With fewer directions extend arbitrarily.
The coordinate changes are over the function field.

At the first working candidate all earlier retained pairs fail
in this context. Maintain the coordinate-changed quotient maps
in their respective solution spaces. A branched pair either
has a zero endpoint, or is covered by a group with its common
direction on a prescribed line. Some branch thus preserves all
the maps. The candidate passes every query on this path.
It is retained. In increasing cost order this also preserves
a cheapest replacement. Replace slots consecutively and use
ordinary matching for the final completion.

## 4. A two-class implementation using only matching

For t <= 2 we also give [pairflats.py](pairflats.py).
One copy suffices with just the two coordinate axes.
Use the generic skew Tutte matrix of H directly. Its kernel
again represents the exposed sets by coordinate functionals.
In fact a maximal principal Pfaffian is nonzero exactly on
the complement of an exposure basis. The generic rank is
twice the matching number by skew elimination and the
independent edge variables. The complementary Pfaffians,
with permutation signs, give the kernel Plücker coordinates:
taking the top nonzero exterior power of the alternating form
gives a volume form on the quotient by its kernel. Contracting
a basis wedge of the kernel into the ambient volume form gives
the same form up to a common scalar.

The two scalar maps must vanish on flats I and J respectively.
We may use this other representation because the genuine
two-class quotient argument depends only on matroid ranks.
Branch for each earlier pair by putting both endpoints in I,
both in J, or one endpoint in their intersection. Stop on
explicit coverage. A branch which adds no rank is unnecessary
since the pair was not yet covered. The depth is at most 2r.

For each flat project x,y modulo it. If either projection
has rank zero, separation fails. If one has rank two and
the other positive, it succeeds. Otherwise each gives one
projective ratio of values at y and x. Separation holds
exactly for different ratios. Zero and infinity are immediate.
For a finite nonzero ratio extend a basis of the flat together
with x to a full basis C followed by x. The ratio is

    minor(C,y) / minor(C,x),

where minor(C,z) is the Pfaffian on the complementary vertices
times the sign of the order C,z,complement, keeping C in
identical order and the complement sorted. This follows by
basis replacement since x,y are proportional modulo the flat.

Compare the two ratios by cross multiplication with signs.
For each induced graph of a nonzero Pfaffian, keep edges in
some perfect matching by forcing one edge at a time. Factor
over connected components of the retained graph, recording
the sign of grouping the vertices. Each factor is irreducible:
multiaffinity partitions variables between any putative factors,
and monomials across factors combine freely. Two allowed
edges sharing a vertex cannot be in different factors.
Connectivity finishes the proof. A component factor equals
the induced Pfaffian on its vertex set, since any internal
perfect matching extends with the other components. Thus
the signed multiset of sorted vertex sets, with multiplicities
subtracted in a ratio, gives an exact equality test by unique
factorization. This reasoning is for principal Pfaffians
with independent edge variables.

For a concrete distinction, take four row vertices 8,9,10,11
with column neighbors respectively

    {2,3,0,1}, {4,5,0,1}, {6,7,0,1}, {2,4,6,0,1}.

Use the ordered list 23,45,67,04,15,24 and force 01 at the
other slot. Only 24 works. The two-flat search of this section
retains just the first five, whereas the three-line search
keeps all six. There are three disjoint one-mark triangles
on the private pairs and their rows. Removing any two leaves
a completion with 01. The code checks the search outcomes.

## 5. Why four constant lines can fail

Take columns x_i,y_i for i=1,...,4 and two more columns u,v.
Four rows have neighborhoods {x_i,y_i,u,v}; two more rows
each see all four x columns. Take all incidences independent.
This is a full-row-rank presentation of deficiency four,
realized by the bipartite graph of the rows and columns.
Prescribe the other slot uv. In the quotient setting u,v
to zero, each y_i is a nonzero multiple of x_i and any two
x columns are independent as coordinate functionals on the
remaining scalar kernel. Thus the four pairs x_i y_i fail
and x_1 x_2 succeeds.

In any solution of (1) separating x_1,x_2 the last two rows
determine the four x directions up to a common projectivity.
Their cross-ratio is nonconstant. Indeed after normalizing
the first two vectors to a basis, the other two are the rows
of a generic two-by-two matrix, obtained by solving the two
equations with an invertible last block. Specializing that
block to the identity already allows arbitrary other rows.

Even allowing one endpoint of a failed pair to be zero cannot
avoid the issue. If all four pairs are parallel or degenerate,
the first four equations imply

    alpha_i det(h_xi,h_u) + beta_i det(h_xi,h_v) = 0

with independent coefficients from those rows. This homogeneous
system on the four entries of h_u,h_v is nonsingular: in the
normalized coordinates set the first two beta values and the
last two alpha values to zero, and the remaining coefficients
to one. Each of the two resulting diagonal blocks is invertible.
Hence h_u=h_v=0 and all h_yi are nonzero. The four directions
cannot simultaneously be prescribed from a finite rational
palette. This obstructs the single-map fixed-line certificate,
not arbitrary algorithms. Section 3 uses two copies here.

## Checks and scope

Run `python threepins.py` beside `pairflats.py` with NetworkX
and SymPy. The three-line checker uses an exponential small
instance version of the block oracle. By the Iwata–Murota
min-max formula discussed on page 2 of the cited Hirai–Iwamasa
paper, the dimension in (1) is the maximum of

    sum_v dim U_v - sum_i dim Y_i,
    U_v = P_v intersect all Y_i over rows i incident to v.

Here Y_i is a plane subspace. Indeed in the shrunk-subspace
formula one can take a direct sum of column projections,
since each variable acts on a single block. For fixed row
spaces the stated U_v are the largest allowed domains.
It suffices to enumerate zero, the plane and the three lines
for each Y_i: merging unlisted lines into a listed one cannot
decrease the objective. A further pin costs no dimension
exactly if some maximizing tuple has U_v satisfying that pin.
Maximizers are closed under intersection, by the dimension
identity and supermodularity. Thus the intersection used
in the code records all forced pins. A plane there does not
certify two-dimensional image.

The tests compare to exhaustive matching on small residual
graphs, check the three-class example, and compare the two-flat
oracle with direct symbolic kernels. The polynomial block
algorithm is invoked as a theorem and is not implemented here.
The four-line obstruction is an algebraic proof. Neither
unrestricted polynomial time for Exact Matching nor formal
verification is claimed.
