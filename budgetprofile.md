# Exact Matching from the affine hull below the target

The endpoint profiles of [NickGuAI](https://github.com/NickGuAI/deterministic-exact-matching/blob/8d959bfed8ed1531edefcb7fa4448e12737ad4f9/research/counts/theory.md)
and [fermionoid](https://github.com/fermionoid/deterministic-exact-matching/blob/0a2ea659187586d71b8c9420281ac85e067d39e9/research/profiles.md)
encode red endpoints by interchangeable types. The latter draft
uses the affine hull of profiles of **all** perfect matchings,
intersected with the target hyperplane. Here we can first discard
all profiles above the target, even without knowing their hull.
This requires a different oracle. We prescribe only a few type
counts while minimizing the cost of the entire matching.

## Theorem

Take a loopless undirected red-blue graph and a target k. Parallel
color choices are allowed. Use the type model of the cited draft.
There are sets S_i of original vertices and an undirected compatibility
graph J on the types, with loops allowed. For distinct u,v a red
edge exists exactly if u in S_i and v in S_j for some ij in J.
Sets may overlap. Blue edges are arbitrary. This representation
can be checked directly. Singletons always work.

Assign each red matching edge to any compatible pair of types
containing its endpoints. Count all assignments. Let y_i count
endpoints assigned to type i and write w for the number of red
edges. Define

    A = { y of assigned perfect matchings with w <= k },
    d = affine dimension over Q of A.

**Theorem.** We can recognize empty A, compute an affine basis
of nonempty A, and decide and construct an exact-k perfect matching
in deterministic time f(d) poly(input). No basis, d, or separate
avoidance oracle is given. The result also applies to w >= k
by minimizing negative red cost instead. The two searches may
be interleaved. In particular either small one-sided dimension
suffices.

The parameter can be two on arbitrarily highly connected graphs
where every edge occurs in a minimum matching and the full profile
hull has arbitrarily large dimension even after intersecting it
with the target hyperplane. An example is given below.

## 1. A sparse query

For any h specified types I, impose rational linear constraints on
just their counts and ask for an assigned perfect matching satisfying
them with w <= k. We show this takes f(h) poly(input) time, including
recovery of the entire profile. The main distinction from fixing
the full profile is that a red edge may have zero, one or two
tracked ends.

Keep all original vertices at demand one. For every i in I add
two nodes L_i and R_i, each with the same as yet unknown integer
demand y_i between zero and |S_i|. Use an uncapacitated multiset
of edges with these exact degrees. Charge zero for the following.

* All original blue edges.
* Edges u L_i for u in S_i.

Charge one for the following, recording a realizing assignment
on untracked ends.

* An original pair u,v with a compatible **untracked** assignment
  at both ends.
* R_i v whenever v has an untracked type j compatible with i.
* R_i R_j for compatible tracked types, including a loop of
  degree two when i=j is allowed.

Membership in a tracked set does not prevent using an untracked
assignment. Every assigned matching gives a multiset of this
form. Conversely, pair the original vertices at L_i arbitrarily
with the incidences at R_i. This replaces each charged edge by a
red edge on the original vertices. Original demand one ensures
all endpoints are distinct, including the two assigned to a loop.
Compatibility gives the required edges. Thus cost and prescribed
counts are exact. For fixed integer demands one can also split
each degree node into that many interchangeable copies and use
ordinary minimum-cost perfect matching.

### The parity relaxation

Write b for the demands and split into 2^h cases y_i=2z_i+s_i,
with s_i fixed in {0,1}. Let T be the nodes of odd demand, now
fixed. Reject odd original order at the outset. Use real edge
multiplicities x with

    x >= 0,    degree(x) = b,
    x(delta(U)) >= 1       whenever |U intersect T| is odd,
    cost(x) <= k.

Include the bounds on y and the query constraints. Only z must
be integral. Loops do not cross cuts. For fixed integer z, before
the cost inequality the edge system is the perfect b-matching
polytope. Thus if the cost bound is feasible, the **minimum**
cost at those demands is attained integrally and is at most k.
The polytope with a budget row need not be integral. Likewise
replacing this inequality by equality would not solve the problem.

Here is a justification including loops. See also [Schrijver,
Min-Max Results in Combinatorial Optimization, (6) and (9)](https://ir.cwi.nl/pub/10149/10149D.pdf#page=26).
Replace each node by b_v copies. Spread each nonloop edge amount
uniformly across the complete bipartite set of copies and each
loop uniformly over distinct pairs within its class. Zero-demand
nodes have zero incident amounts. At demand one, the singleton
cut precludes a positive loop. Every copy has degree one.
An odd cut consisting of entire classes satisfies the given cut
inequality. If it splits a class of size b into r and b-r, at
least 1/b of every external amount from that class crosses.
For a loop the fraction crossing is

    2r(b-r)/(b(b-1)) >= 2/b.

The class alone therefore contributes at least one. By Edmonds'
perfect matching polytope theorem the lifted point is a convex
combination of perfect matchings. Project them back. Conversely
every integral multiset of the prescribed degrees satisfies the
odd cuts by parity.

For real z in the LP we keep exactly the same fixed list of cuts.
They admit polynomial separation by the [Padberg-Rao odd cut
method](https://www.or.uni-bonn.de/~held/combo/1415/lecturenotes/CombOpt.pdf).
Indeed mark a Gomory-Hu tree edge when either shore of its
fundamental cut contains an odd number of T. The marked edges
have odd degree precisely at T, as seen by rooting the tree.
Every T-odd cut crosses a marked tree edge. Its fundamental cut
has no larger capacity by the minimum-cut property. Nonnegativity
is checked first. Hence we have exact rational LP optimization
by the standard separation-optimization equivalence of Groetschel,
Lovasz and Schrijver. The extended LP is bounded, with polynomial
inequality encoding length.

### Integer search without enumerating a grid

For clarity, the following details explain the parameter dependence
with an implicit LP. We use Lenstra's fixed-dimensional argument
in the simplex form of [fermionoid, section 7](https://github.com/fermionoid/deterministic-exact-matching/blob/0a2ea659187586d71b8c9420281ac85e067d39e9/research/profiles.md).
Here all continuous optimization is directly over our parity LP
and its linear sections, including at nonintegral z.

Project to the h coordinates z. At each recursive call in dimension
l we have an integer affine substitution into z. Optimize any
linear objective on the projected section via the extended LP.
Break ties successively on the l coordinates to get an extreme
point. Reject empty sections. Grow an affine basis by optimizing
normals to the current span in both directions. If a nontrivial
affine equality holds throughout, clear denominators, test integer
solvability by gcd and parameterize all its integer solutions via
a unimodular column transformation. Recurse in lower dimension.
At dimension zero test feasibility.

In full dimension use the l+1 independent points as a simplex.
Maximize and minimize each barycentric coordinate. If any absolute
value exceeds two, replace that vertex with the corresponding
extreme point. Volume more than doubles. When this stops, map
the simplex to the unit coordinate simplex by x=v+Vz', using
one vertex and its edge matrix. The whole transformed section
lies in [-2,2]^l. The integer lattice becomes a translate of
V^{-1} Z^l. Use an LLL-reduced basis b_i of this lattice with
Gram-Schmidt vectors b_i^*, with squared lengths decreasing by
at most a factor two per step.

Round the simplex barycenter to the translated lattice by nearest
plane. If the rounded point is in the simplex we are done. Otherwise
its distance is at least 1/((l+1)sqrt(l)), the inradius about
that center. The rounding error is at most half the square root
of the sum of squared Gram-Schmidt lengths. Thus some such length
is at least 2/(l(l+1)), and the last length is at least this
times 2^{-(l-1)/2}. The dual vector

    u = b_l^* / ||b_l^*||^2

has norm bounded in l alone. Its pullback V^{-T}u is a nonzero
integer normal. The width along it is at most 4 sqrt(l) ||u||.
Enumerate the integer levels in this range by LP optimization
and recurse by the same gcd substitution.

For the bit bound, the original bounded LP has polynomial-bit
vertices by minors, hence so does its projection. A facet and
affine-hull description in h coordinates has f(h) poly(input)
bit size **per row** by minors of projected vertices. This
description is only for analysis. Given rows of bit size L in
dimension l, vertex extraction and simplex determinants have bit
size O_l(L), so only O_l(L) doublings occur. Each replacement uses
a section vertex. Clearing a common denominator in the lattice
basis, standard LLL size bounds and Euclidean elimination give
the next normal and substitution with O_l(L) bits. In particular
the reduced basis lengths are bounded by a dimension-dependent
factor times the largest input basis length after scaling.
Substitution into the low-dimensional rows again gives O_l(L)
bits per row. Only h levels are needed. This avoids repeatedly
multiplying bit lengths by the size of the extended formulation.
LP calls still use that formulation with the composed substitutions.
The number and cost of calls are f(h) poly(input). At an integer
answer, recompute a minimum-cost expanded matching to recover
the assigned witness.

## 2. Learn the budget hull using only sparse queries

Find a minimum matching and assign its edges, or reject if none
is affordable. Start a sample at its profile y^0. Let r be the
current affine dimension and choose r pivot coordinates I of the
sample differences. Each other coordinate j satisfies on the sample

    y_j = c_j + sum_{i in I} a_ji y_i.

Ask whether any affordable profile violates this equation. Clear
denominators and test the two strict directions separately as
integer inequalities. Only r+1 types are tracked. A witness raises
the dimension. Restart until no witness exists. These equations
describe the sample affine hull, so we have the true affine hull
of A. There are polynomially many queries with h <= d+1, and
all coefficients have polynomial bit length by minors.

Finally substitute the equations into sum_i y_i = 2k. The resulting
single linear equation uses only I. Run the sparse query once
more, keeping the cost **inequality**. Every returned affordable
profile satisfies the learned equations, so its actual total is
exact. Every target matching has an assignment and is eligible.
This is an existence and witness algorithm, with no appeal to
signed coefficient noncancellation.

## 3. A gap that survives edge pruning

Take m >= 1, q >= 3 and s=2q+3. Use m+2 chains of lengths

    q^2 (m copies), q, q+1.

A length l chain has l disjoint red complete bipartite graphs,
each with shores of size s. Call the shores left and right in
order. Link each right shore to the next left shore by a complete
blue bipartite graph. Make the last right shore a blue clique.
Combine the first left shores of **all** chains into one blue
clique. These are all the edges. Deleting fewer than s vertices
leaves every shore nonempty and the graph connected.

In a matching the red counts along one chain are equal by the
intervening blue links. Their common value x must be odd by the
last clique. All choices 1,3,...,s are independent. Match the
chosen red endpoints and then fill the blue links and cliques.
The large clique has even remainder on each first shore. Every
edge is possible when all x are one, since a requested blue
edge can be avoided by the choices of red endpoints. Thus every
edge occurs at the minimum a=m q^2+2q+1.

Use the red twin classes, exactly the individual shores. Each
chain contributes one independent profile parameter. The full
affine hull has dimension m+2 and its target hyperplane section
dimension m+1. Set

    g = q^2-q-1,       k = a+2g.

All long chains are fixed at one within budget. Increasing either
short chain independently to three is affordable, giving d=2.
The target requires g=q i+(q+1)j with i,j nonnegative integers.
Modulo q we get j >= q-1, already too large. Yet g is an integer
combination of the two lengths, and k-2 and k+2 are attainable
by (i,j)=(0,q-2) and (q-1,0). Thus neither the parity nor the
unrestricted lattice test decides this missing interior count.
The comparison concerns the same representation. It gives no
lower bound against other preprocessing or other algorithms.

## Reproduction and limits

Run `python budgetprofile.py` with NetworkX 3.x and SymPy.
This exact checker replaces the integer search by a grid on
the tracked types. It checks the affine basis and exact answer
for every target on 121 small graphs, plus five partial
prescriptions per graph, against direct enumeration of assigned
matchings. It checks the chain formulas by enumeration of count
vectors for m=3 and q=3 through 8.

Run `python budgetcuts.py` with NumPy and SciPy as well. This
second version uses a numerical mixed-integer solver with odd
cuts generated from a Gomory-Hu tree. It compares with enumeration
on 177 target queries. Positive witnesses are checked using
ordinary matching. Numerical infeasibility is not a certificate.
A six-vertex regression is included because presolve in the
local SciPy 1.16.3 setup rejected a feasible point. Presolve is
disabled. Neither checker implements the theoretical ellipsoid
and lattice runtime guarantee. No proof assistant was used.

The budget dimension can still grow linearly, for example on
independent squares with opposite red edges and a budget allowing
one square to switch. The theorem does not establish deterministic
polynomial time on unrestricted Exact Matching.

