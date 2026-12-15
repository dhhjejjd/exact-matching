# All linear relations on inverse skew circulations

Let G be a finite simple factor-critical graph. Thus G is odd
and deleting any one vertex leaves a perfect matching.
A skew circulation is a rational skew matrix C supported on
the edges with row sums zero. Fix a vertex p. When C with
row and column p deleted is invertible, denote its inverse
by M, extended by a zero row and column at p.

**Triangle-span theorem.** The rational linear span of all
such M consists exactly of the skew matrices H pinned at p
satisfying

    H[i,j] + H[j,k] + H[k,i] = 0                            (1)

whenever deleting i,j,k from G leaves **no** perfect matching.
There are no further linear equations. In particular a basis
is computable in deterministic polynomial time by ordinary
matching and integer additions.

The same description holds for restrictions to any connected
induced vertex set T containing p, using just the triples in
T. The matching tests still take place in the **whole graph**.
For an arbitrary set of contacts one may always compute the
global basis first and then restrict it.

This answers the internal linear-span question from
[flowblade](flowblade.md) without any cycle or width bound.
It leaves the separate marker calculation open in general.
The proof uses the usual generic skew matching matrix and
Pfaffian cofactors. The extra ingredient is a pole at a
factor chosen by an edge across components of a graph of
failed triples. A factor need not be exclusive to one vertex
in the full graph.

## 1. The dimension and a basis

Take a vertex order beginning at p with connected prefixes,
for instance the order of a breadth-first search. Stop at T
if working with a connected restriction, searching inside T.
When adding x to a nonempty prefix U, form the graph L_x on
U in which y,z are joined if G minus x,y,z has **no** perfect
matching. Write c_x for its number of components, counting
isolated vertices.

The dimension is

                            sum_x (c_x - 1),                 (2)

summing over additions after p. For each component choose
a spanning tree with a root, choosing p as root in its own
component. Choose H[x,root] freely except at p, where it is
zero. Propagate along each tree from parent y to child z by

                       H[x,z] = H[x,y] + H[y,z].

Fill the opposite entries by skew symmetry. Setting one free
value at a time to one and all others to zero gives a basis.
The proof below shows that even the nontree equations hold.
It follows that (2) is independent of the connected order.
The integer entries have polynomial bit length since each
step uses at most |G| additions along a tree for one entry.

For a complete graph of odd order n the dimension is
binom(n-1,2). For an odd cycle of length at least three it
is one, as also follows directly from its one-dimensional
circulation space. Connectivity matters for the restriction
statement. Take two triangles sharing just a vertex s. On
the four vertices other than s every triple deletion works.
Yet the full span has dimension two by (2), so restriction
cannot give the entire three-dimensional pinned skew space
on those four vertices.

## 2. Matching coordinates and the easy inclusion

Use a generic skew matrix K with one independent variable
per edge. Write P_A for the Pfaffian deleting A, using
subscripts such as P_x or P_xyz. It is nonzero exactly for
a perfect matching after deletion, since distinct matchings
give distinct monomials.

The null vector t of K normalized by t_p=1 has entries
given by signed P_i divided by signed P_p. Put

                     C = diag(t) K diag(t).

This has zero row sums and all pinned minors invertible in
the function field. Its pinned inverse has entries

         M[i,j] = (K with p deleted)^{-1}[i,j] / (t_i t_j)   (3)

for i,j different from p. Conversely every circulation of
corank one is recovered by taking K=C. Thus identities in the
generic coordinates test exactly the rational span in the
statement. Indeed generic nonvanishing can be realized over
the infinite field of rationals off finitely many polynomial
zero sets.

One may change pins by recentering. More explicitly, a pinned
inverse pairs zero-sum demand vectors: solve C v=b with v
zero at the pin, then pair v with another zero-sum vector.
The missing equation holds by the row sums and the solution
is unique up to constants without pinning. In particular (1)
is the entry on i,j after recentering at k. By (3) and the
Pfaffian inverse formula it is zero whenever P_ijk=0. This
proves inclusion in the proposed space, and the forest
calculation in Section 1 is an upper bound on its dimension.

## 3. A useful degeneration at x

Fix an addition x with old prefix U. If c_x=1 the upper
bound on the dimension increase is zero. Suppose c_x>1.
Since G[U] is connected, choose an actual edge yz of G[U]
across two components of L_x. In particular P_xyz is nonzero.

Let A be K with x deleted. The variable on yz occurs in
P_x=Pf(A) since its derivative is, up to sign, P_xyz.
Take the irreducible factor F of P_x involving that variable.
Work initially just in the polynomial ring on edges away
from x. Put B equal to the vertices incident with variables
occurring in F. The following two facts will be used.

* If b belongs to B and P_xbu is divisible by F, then
  P_xbu is identically zero. It omits every variable incident
  with b, while F involves at least one.
* On any edge uv whose variable does not occur in F we have
  F dividing P_xuv, by differentiation of P_x.

Pass to the fraction field modulo F. This is legitimate since
F is irreducible over the rationals. A has corank exactly
two: its Pfaffian vanishes but P_xyz survives by the first
fact. Let W have two columns forming a basis of its kernel
and denote row v by W_v. Then

    det(W_u,W_v) is nonzero  iff  P_xuv survives modulo F.     (4)

Indeed the coordinate subspace obtained by deleting u,v
is complementary to the radical exactly when its restricted
form is nonsingular.

We claim the following on U.

1. Every W_v is nonzero. Otherwise v would be linked in L_x
   to both y and z by (4) and the first fact, impossible.
   The rows y and z themselves are independent.
2. The projective classes of W_v are exactly the components
   of L_x. Every link in L_x has parallel rows by (4).
   Conversely walk in G[U] from any vertex to the first
   vertex b of B on a path toward y. Until reaching b every
   traversed edge has a variable outside F. By the second fact
   its rows are parallel, so the starting row is parallel to
   W_b. Thus every projective class has a representative b in
   B intersect U. Every other member v in the class is linked
   to b in L_x by (4) and the first fact.
3. The rows on **all neighbors of x** span two dimensions.
   Indeed x has a neighbor in U by connectedness of the new
   prefix. Take a representative b in B intersect U of that
   neighbor's class. As G-b has a perfect matching, x can
   there be matched to some neighbor u with P_xbu nonzero.
   This polynomial survives by the first fact. Thus W_u is
   independent of W_b. Here u need not belong to U.

No assumption was made on the rows at vertices outside U
except what was proved about the neighbors of x.

## 4. Independent directions over the old prefix

We show that the projection of the actual span on U union
{x} to the span on U has kernel of dimension at least c_x-1.
Write K with x first as

                      [  0   a^t ]
                      [ -a    A  ].

The entries of a at neighbors are still fresh indeterminates.
On the degeneration of Section 3 the row b=a^t W has two
independent linear coordinates by claim 3. The kernel of K
now has dimension one: the x coordinate must be zero by
multiplying the lower equations by W^t, and the remaining
part is W s with b s=0. Normalize by W_p s=1. This is
possible since b is generic in two dimensions. For each
v in U the resulting t_v=W_v s is nonzero, while t_x=0.
In particular K with p deleted stays invertible.

Multiply (3) by t_x **before** reducing modulo F, and restrict
to U union {x}. Entries inside U vanish. For the column x
the remaining entries are v_i/t_i, where v is column x of
the inverse of K with p deleted, extended at p by zero.
This column solves K v=e_x on rows other than p. The missing
row also holds, because the null vector has t_x=0 and t_p=1.
Consequently v_x=0, the remaining part of v equals W q,
and

                      W_p q=0,        b q=1.

Together with W_p s=1 and b s=0 this gives

             v_i/t_i = det(W_p,W_i) / det(W_i,b).             (5)

The entries vanish on the class of p and are constant on
each other projective class. The c_x-1 resulting rational
functions are linearly independent over the field of the
degeneration away from x. The numerators are nonzero constants
and the denominators are pairwise nonproportional linear
forms in b. Clear denominators and restrict to each line
separately.

For precision about the fields, every rational linear equation
of the actual span holds identically on the generic inverse.
It still holds after multiplication and reduction above since
all denominators left in the restricted entries survive. Thus
the vector supported on column and row x just obtained lies
in the scalar extension of that span. By (5), every rational
linear equation of the span must vanish separately on each
of the c_x-1 skew stars having a one in column x on a single
nonpin class and zeros elsewhere in that column. These rational
stars therefore lie in the actual restricted span. They are
independent and invisible on U.

Projection onto the old restricted span is onto by definition:
both restrictions use the same global family of circulations.
This proves the lower bound at every step. Comparing with
the forest upper bound proves (1), (2), and the basis algorithm.

## 5. Implications and checks

[Flowblade](flowblade.md) needs the span of a pinned inverse
on each site, acting on zero-sum demands. The matrices above
are generators of that linear span, not necessarily individual
inverse matrices. This suffices because the polarized column
in [equation (3) there](flowblade.md#3-from-quadratic-expressions-to-a-linear-matroid)
is linear in the inverse. Taking the global basis first is
important even for demands on a few disconnected ports.

Both exact generic basis algorithms now allow arbitrary site
graphs. The deterministic bounds for localization, and hence
for the red-count spectrum with witnesses, become

* f(r,h,u) poly(N) for the marker calculation by simultaneous
  systems, with h rounds and maximum batch size u.
* g(r,w) poly(N) for a supplied width-w tree decomposition of
  the marker graph alone.

Here r is the number of supplies minus the number of sites.
In the Exact Matching application it equals |T|-def(G-T) for
the set T of red endpoints. The remaining difficulty includes
testing signed expressions on the marker graph without those
extra parameters, as well as removing dependence on r for a
general polynomial-time bound.

Run `python trihom.py` with NetworkX and SymPy and the adjacent
[flowblade.py](flowblade.py) and its dependencies. It compares
the span and joint rank against direct Pfaffian coefficient
expansion on all 431 factor-critical atlas graphs of orders
3, 5 and 7, and on 24 larger examples. It checks all failed
triangle equations including those skipped by the forests.
The implemented matching algorithm does not need factorization
or the pole construction. These are finite regression checks,
with no proof-assistant claim.
