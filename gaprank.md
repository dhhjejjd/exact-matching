# Exact Matching as one exchange from a known basis

Give a simple red-blue graph H independent edge variables over Q,
with rational function field K. For one fixed vertex y take the rows

    r_i(z) = ± Pf(H − y − i),     r_y = 0,

with each red edge marked by z. Use a fixed vertex order. A row is
a vector of coefficients over K, so dependence means a relation with
scalars **independent of z**. These are the single-input rows of
[pencil](pencil.md). Suppose a basis B of all rows is given.
For b₀ in B and s' outside B, can s' replace b₀?

**Reduction.** A deterministic polynomial algorithm for this exchange
question would solve general Exact Matching, including witness search.
It suffices to handle connected matching-covered graphs of maximum
degree three in which the red edges form an **induced matching**.
Even B together with all the proposed replacements is an independent
vertex set in the graph. Bipartite inputs stay bipartite.

In fact for the entire original instance one graph, one basis
and **one fixed outgoing row** work for every target. The full rank is
known. Only one coordinate of the entering row, in that basis, is at
issue. Compare [detbasis](detbasis.md), which finds some basis and
can repair a single lost name when the replacement is free to choose.

## Two relatively prime polynomials

Test the original graph for a perfect matching. A failure can be
replaced by a fixed no-instance, say a blue edge with target one.
Keep just the edges lying in some perfect matching by testing
endpoint deletions. Add a separate red edge and increase the target
by one. In each component choose a supported edge ac, including
the added edge. Introduce two vertices x,r with a blue edge xr.
For each chosen ac add xa of the color of ac and rc blue.
Call the result G. It is connected and matching-covered. Indeed
xr permits all previous perfect matchings. When xr is unused,
parity forces x and r into the same component, where their edges
can be replaced by ac at equal cost. Conversely each chosen edge
occurs in some matching, so both new links are supported. This
preprocessing preserves bipartiteness by orienting the shores in
each component consistently.

Write

    p = Pf(G),     q_i = Pf(G − x − i),     I = {i ≠ x : q_i ≠ 0}.

Set b to the least exponent across the q_i for i in I and b+d to
the greatest. Ordinary weighted matching computes these numbers.
Expansion at x places all exponents of p in [b,b+d+1].
We have d≥1: deleting x,r permits the original matchings with
the extra red edge, and deleting x and its endpoint a on that
edge permits those same matchings with rc instead.

The polynomials z^(−b) q_i have gcd one. Indeed the unmarked Pfaffian
of G is irreducible by the vertex multigrading argument in
[ratios §3](ratios.md#3-cancel-before-optimizing). In the Laurent
ring in z with polynomial edge variables, marking is an automorphism.
Treat the incident edge variables at x as indeterminates. A common
nonunit divisor of their coefficients would factor p, since the
other factor still depends on those variables. By Gauss's lemma
this excludes a common factor of positive degree away from z=0
over the field of the other edge variables. Field extension preserves
the Bezout identity, and taking all of I can only reduce the gcd.
The normalization removes the common power of z.

Take two linear combinations f₁,f₂ of these normalized polynomials,
with independent new variables as coefficients, allowing fixed signs.
Both have degree d and they are relatively prime. For example the
first has degree d by independence. At each of its roots some
normalized q_i is nonzero, so the second cannot vanish there with
its fresh coefficients. Hence

    z^a f_j     (j=1,2 and 0≤a<d)

form a basis of polynomials of degree below 2d. A dependence would
give multipliers of degree below d for a relation between coprime
degree-d polynomials, forcing both multipliers to vanish.

## A graph realizing the shifts

Add blue edges sx, u_j v_j and u_j i for j=1,2 and every i in I,
using five new vertices s,u₁,v₁,u₂,v₂. At s attach a private path
of length 4d, and at each v_j one of length 6d. Position zero is
the attachment vertex. Edge number l, from l−1 to l, is red for
odd l and blue for even l. Add a new vertex y joined by blue edges
to exactly the three far ends.

Every edge is supported. Matching y to the end on s permits any
old perfect matching, using u_j v_j. Matching it to the end on
v_j uses sx and permits any u_j i with a matching counted by q_i.
The chosen path uses odd edges, the others even edges. These
choices also cover every path edge. In the bipartite case all i
in I are opposite x, and s,v₁,v₂ are on that same shore as I.

Delete y throughout. Ignore nonzero constant row scalings and
divide all rows by z^b. At position 2a the rows are

    on s        z^a P,       P = z^(−b) p,
    on v_j      z^a f_j.

Indeed the prefix uses the odd edges and the suffix the even ones.
The two intact paths force their even edges. Deletion on v_j forces
sx and leaves u_j to choose i, which realizes the independent
coefficients above. Signs are consistent up to a row sign: put path
interiors last in the vertex order, so each forced path pair can be
removed consecutively without changing the relative signs of core
terms. Odd positions leave an odd suffix. Deleting an old vertex
i gives a scalar times the normalized q_i or zero, since sx and
both u_j v_j are forced. Deleting u_j leaves its v_j path unmatched.
Thus every normalized row has degree at most 4d.

Select on **each** v_j the positions 2a with

    a = 0,...,d−1    or    a = 2d+1,...,3d.

These 4d rows are a basis for the hyperplane missing coefficient
2d in degrees 0 through 4d. The two intervals give disjoint copies
of the basis proved above. Add position 2d on v₁ (shift d) as b₀.
Its coefficient at degree 2d is the leading coefficient of f₁,
so this gives a full basis B.

For target k put h=k−b. Reject if h is outside [0,d+1]. Take the
entering row on s at position 2(2d−h), which is in range even for
d=1. Its missing coordinate is exactly

    [z^(2d)] z^(2d−h) P = [z^k] p.

Up to a nonzero scalar and sign the exchanged determinant is this
coefficient times Res(f₁,f₂)², by expansion along column 2d.
Distinct matchings of G use distinct edge monomials. Thus this
exchange is valid exactly at the feasible counts. This argument
keeps the signed determinant, including possible cancellations.

## Degree reduction without increasing the rank

Simultaneously replace **every** vertex except y of degree t
(here t≥1) by a blue path on 2t−1 vertices. Its odd positions are
ports for the t old edges, one per port. Keep y unsplit. The graph
is still connected, subcubic and bipartite when appropriate.
Every endpoint of a red edge is a port, and no two ports are
adjacent except by their own external edge. This proves the
induced matching claim. Take any one port of each named row.
The original names were pairwise nonadjacent by construction.

An intact replacement path uses exactly one external edge: it needs
one by parity, and between consecutive used ports there would be
an odd interval. Each choice forces the interiors. Since every
external edge was supported, every port choice occurs, supporting
all path edges as well. Deleting one port forces no external edge
there and realizes the old deletion. To see that the variables and
signs are consistent across rows, order each path consecutively.
Eliminating consecutive forced pairs leaves the old vertex order.
The internal matching product for an intact path depends only on
the chosen port. Absorb these products at both ends into the
corresponding external variable, an invertible diagonal rescaling
over the field of internal variables. The deleted path contributes
only a row scalar.

For full rank we must also bound rows deleting an **even** position.
The two odd pieces each use one external edge. After contraction
this is a covering of the graph minus y with one doubled vertex w.
Removing either of its edges wi gives a perfect matching after
deleting y,i. Thus the lower bound b persists. If either edge is
blue, drop that one and the upper bound b+4d persists as well.
Two red edges are possible only at an old vertex of G, in which
case i is old and its deletion gives degree at most b+d. Adding
one still fits. This proves that no hidden extra columns are
needed and B remains a basis.

Size is O(|V(G)|+|E(G)|) after splitting. Targets outside the
range can also be mapped to a fixed no-exchange, by applying the
construction to a single blue edge at original target one: b=0,
d=1, k=2, and the only feasible adjusted count is one. A decision algorithm also
finds an original witness by testing edge choices and reducing the
remaining target on the smaller graph. The decision reduction needs just one exchange query. It does not provide an algorithm for
prescribed exchange or a reverse reduction for arbitrary row sets.

[gaprank.py](gaprank.py) builds both graphs and checks the signed
rows directly, including all extra vertices, against independently
enumerated original count sets. Modular trials are finite checks,
not proofs of generic vanishing. No proof assistant is used.
