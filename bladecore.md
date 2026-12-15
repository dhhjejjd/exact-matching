# Localizing the odd components that need more than one exit

Let G be an undirected red-blue graph with a perfect matching.
Reject nonexistence by ordinary matching first. Write T for the
vertices incident with red edges and set

    r = |T| - def(G-T),        def(J) = |J| - 2 nu(J),

where nu denotes maximum matching size. This is the largest number
of vertices of T one can delete and leave a blue perfect matching.
It may exceed twice the largest attainable red count.

**Localization theorem.** In the Gallai–Edmonds decomposition of G-T,
one can restrict all but at most

                         binom(r,2)

of the factor-critical D components to **one exit each**, preserving
every possible set of supplies they occupy together. This works
simultaneously for every choice of the exterior matching. The bound
is sharp for that requirement. There is a randomized polynomial-time
construction. Its output can lose witnesses on a bad sample, but
cannot create false witnesses.

**Deterministic theorem.** Sections 4–6 give polynomial-time tests
and replacements. Let b be the number of components left untreated.
All red totals with witnesses can be found deterministically in

                       f(r+b) poly(input size).

In particular b=0 suffices even with arbitrarily many components.
Each of the following conditions, tested separately per component,
suffices to remove it from b.

* At most three ports can be simultaneously exposed internally.
  This includes every component with at most four ports.
* Some vertex sees every supply adjacent to the component.
* The component belongs to a set of components with at most three
  more neighboring supplies than components.
* Its one-triple test fails or forces two jointly avoidable
  baseline supplies, as defined in Section 4.

The two theorems are distinct. The first would give deterministic
FPT in r if we could find a suitable small set deterministically.
The second does not bound b by r. Neither gives a deterministic
polynomial-time algorithm for unrestricted Exact Matching.

The motivation is the [odd-ring obstruction](ringcover.md).
Instead of preserving all choices inside individual rings, we
preserve only the set of names consumed **across the entire family**.
The algebra uses the classical Tutte and Pfaffian matching test.
For related representative sets via skew matrices see
[Wahlström](https://arxiv.org/abs/2306.03605v2). Here the objects
we select are whole odd components, and the common space is a
quotient by their compulsory one-exit vectors. No priority claim
is intended.

## 1. The interface

Apply [Gallai–Edmonds](repairpairs.md#1-the-exposure-matroid)
to G-T. Let the D components be sites D_1,...,D_m. Let Q be the
union of T and the A part, called supplies. Then n=|Q|=m+r.
The remaining C part has a perfect matching. Each site has odd
order, can expose any one vertex by an internal matching, and
has no outside neighbors except supplies. Its vertices with supply
neighbors are its ports. All internal and site-to-supply edges
are blue. The exterior consists of Q, C and all edges on them,
including every red edge.

Keep only the sites, the supplies and the internal and exit edges,
dropping all exterior edges. Call a subset X of Q feasible if we
can cover the sites and precisely X. In a singleton state each
site uses one exit. This is just saturating m markers, one per
site adjacent to all its supply neighbors. A full matching
implies such a saturation by retaining one exit per site.
Conversely a marker saturation leaves r supplies unused.
Gallai–Edmonds in G-T provides a saturation using every A vertex,
so the r unused supplies can all be in T. Matching C internally
proves the claimed deletion interpretation of r. The upper bound
also follows immediately from the deficiency of G-T.

All interface arguments below apply directly to arbitrary disjoint
factor-critical sites with a saturable marker graph. When lifting a
solution, retain the exterior matching, then use ordinary matching
on the original sites with just the occupied supplies and no
exterior edges. We need not recover any particular exit profile.

## 2. A common exterior algebra

Give each physical edge its own indeterminate over the rationals.
Use the exterior algebra on the site and supply vertices, writing
products for wedges. For an ordered edge uv put its variable times
u v in the edge sum. Exponentiating the sum gives the product of
one plus each edge term, since the terms commute and square to
zero. A coefficient on an ordered vertex subset is its signed
Pfaffian matching polynomial. Different matchings have distinct
monomials, even with parallel edges.

For site i extract all its internal vertices from the exponential
of its internal and exit terms, leaving the supply generators.
The resulting odd form is

                         c_i a_i exp(B_i),                    (1)

with nonzero scalar c_i, vector a_i and bivector B_i. Work over
the rational function field. To check (1), put one site vertex
last among its vertices. The other 2s vertices have an invertible
generic internal skew matrix K by factor-criticality. In block order
these vertices, last vertex, supplies, write the full skew matrix as

                [ K    W ]
                [-W^t  L ].

Completing the alternating square gives the remaining matrix
L + W^t K^(-1) W. Indeed the triangular congruence with upper
right block -K^(-1) W removes the off-diagonal blocks. Equivalently
one translates the first generators by linear forms in the rest,
which does not change their top coefficient. That coefficient
contributes c_i=Pf(K). The remaining terms are last vertex times
a_i, and the supply form B_i. Extracting the last vertex gives
(1). The empty pivot uses c_i=1. Signs use one fixed vertex order.

The vector c_i a_i lists the one-exit coefficients. In particular
the nonzero coordinates of the a_i are algebraically independent
over the field of internal variables. Each is a linear form in
its own nonempty group of exit variables with a nonzero cofactor.
Thus A=a_1 ... a_m is nonzero by marker saturation.

Let V be the supply space modulo the span of those m vectors.
Its dimension is r. In any expression multiplied by A, remaining
factors may be computed in the exterior algebra of V. Indeed the
kernel of multiplication by A consists precisely of forms killed
by that quotient, as seen by extending the a_i to a basis.
Write bar for projection.

Tag each site by z_i to the power (number of exits minus one)/2.
Up to a common sign and the product of the c_i, the joint form is

                       A exp(sum_i z_i B_i).                 (2)

The tags count pairs of extra exits because the term of order j
has supply degree 1+2j. Extracting site vertices in the joint
product introduces only a fixed sign since all site exit degrees
are odd. A supply coefficient is nonzero exactly for feasibility,
also with any fixed vector of tag powers. This uses distinct edge
monomials before any substitution. Support permutations of a
skew matrix alone would not justify it.

## 3. A quadratic set of sites

Select sites J giving a basis of the span of all projected B_i.
There are at most dim exterior-square(V)=binom(r,2). Restricting
the other sites to singleton states sets their z_i to zero.
The original untagged sum of projected bivectors is a linear
combination of the selected ones. Substituting those coefficients
for the selected tags in the restricted form therefore recovers
the unrestricted form with all tags one. If a supply coefficient
was nonzero, the restricted polynomial in the remaining tags
cannot have been identically zero. Conversely the restriction
only removes matchings. This argument preserves X, not the split
of exits among sites.

For a randomized construction evaluate independent edge variables
uniformly from 1,...,L over the rationals. Use the displayed
elimination, a quotient basis, and ordinary column elimination.
On a singular pivot or lost marker rank just keep everything.
For an explicit error bound let h be the largest s+1 over sites
and M=binom(n,2). Consider the columns c_i a_i and the matrix
with first block all (c_i a_i) wedged with supply unit vectors,
followed by all c_i B_i. Their entries have degree at most h
by Pfaffian cofactors of K, including the empty case. Preserve
one nonzero maximum minor of each matrix and all pivot Pfaffians.
By the polynomial root bound the failure probability is at most

                  ((m+M) h + sum_i s_i) / L.

The first block has fixed rank when the marker rank survives.
Thus sampled independent extensions of that block lift to
independent extensions of full generic rank. This avoids a
union bound over X. Rational elimination has polynomial bit
complexity by determinant bounds. Empty families need no sampling.

**Sharpness.** Take r shared supplies and one triangle for each
unordered pair of them. Give each triangle its own private supply.
Connect its three vertices separately to that private supply
and to the two members of its pair. For X consisting of all private
supplies and just one shared pair, every site must use its private
exit. The two extra exits must occur together, forcing the unique
site of that pair. This requires all binom(r,2) sites across the
queries. One may force any such X by attaching exterior leaves to
the supplies outside X. This is not a lower bound for just one
target count on a fixed exterior.

## 4. A deterministic test using one triple

Keep all sites except i as markers. Require exactly three exits
from i by padding with r-2 independent dummies adjacent to all
supplies, omitting exterior edges. If r<2 or this perfect matching
test fails, reduce i to a marker. Indeed this tests precisely
whether A B_i is nonzero, hence whether the projected B_i is
nonzero. Dummies here are only a combinatorial way to try all
occupied sets of size m+2.

Call a supply compulsory if every successful triple test uses
it on the site side. Test by omitting that supply and one dummy,
with every supply compulsory if r=2 and the test succeeds.
If two compulsory supplies u,v can simultaneously be avoided by
a saturating baseline marker assignment, use a marker for i
and add one optional blue edge uv on Q.

To prove this rule, wedging A B_i with u or v gives zero since
every nonzero coordinate contains both names. The images of u,v
in V are independent by the baseline test. Thus the projected
B_i is a nonzero multiple of their wedge, by expanding in a
basis starting with these two vectors. In (2) this is an
invertible scaling of the tag of the optional edge. Such
replacements, including zero bivectors, are valid simultaneously.
For clarity, (2) on the replacement side really does test matching
support. The replaced marker entries are independent over the
variables of all untouched sites, and one can use distinct tags
for all optional edges. Hence different choices cannot cancel
identically. Keep auxiliary edges separate from exterior edges
even on coincident endpoints.

## 5. Small supply surplus

For a set Z of markers let W be the union of their neighborhoods
and d=|W|-|Z|. The minimum d over sets containing i is found by
a minimum cut. Give source-to-marker and supply-to-sink arcs unit
capacity, make the former at i infinite, and add infinite arcs
from markers to neighbors. The cut value is m+d. A value larger
than m+n suffices for infinity.

Suppose d<=3. We can replace site i by its marker plus optional
blue edges within W. If i uses extra exits, every other site in
Z is in a singleton state since each extra pair uses two supplies.
For d<2 only the marker is needed. For d=2 test whether i can
use three exits with all others in Z singleton and all W used.
If so, add an edge on any two supplies left free by a baseline
saturation of Z. Otherwise add nothing.

For d=3, call x in W good if i can use three exits with the
others singleton and just x free in W. Add a pair uv if the set

    {x in W minus {u,v} : Z can leave u,v,x free at baseline}

is nonempty and consists only of good names. Stop when these
sets cover all good names. All tests use ordinary matching.
At most one such edge can be used by the surplus bound.

Here is why every good x is covered. Baseline free triples are
the bases of a rank-three matroid, the dual of the transversal
matroid of the marker graph on Z,W. Let F be the bad names.
In this matroid no good x belongs to the span of F. Otherwise
extend a basis of F to a baseline free triple B, necessarily
excluding x. Use the actual site i and markers for the others.
Compare a matching exposing B with a matching exposing x.
Their symmetric difference has a path from x to some y in B.
Switching it in both matchings gives a matching exposing just y
and one exposing B-y+x. The former must use a triple, the latter
only singleton exits, by counting. So y is good. But then B-y
still contains the basis of F and spans x, a contradiction.

Extend a basis of F together with x to a baseline basis. Removing
x gives the desired pair. No bad name can complete it. This
also covers the case F empty.

Use these replacements successively after Section 4. Treat earlier
optional edges as fixed exterior choices in each comparison.
Every original site or remaining marker in Z needs at least one
name of W. When i spends the extra pair, the others can therefore
be represented by their baseline markers. The conversion preserves
exactly the supplies occupied by this group. With no extra pair
at i, just exchange its marker and singleton state. This proves
the argument even when the chosen groups overlap.

## 6. Local rules and the final instance

Apply local replacements last. A site with a port p adjacent to
every one of its neighboring supplies splits into a marker and
the original site minus p, retaining its remaining exit edges.
To see this, if p is internally matched compare that internal
matching with a fixed matching exposing just p. Switching the
path from p to another exposed vertex transfers that vertex's
supply to p. Other exits are unchanged. Conversely the marker
can always be implemented by p.

For the other local rule let P be the ports of D and put
h=|P|-def(D-P). This is the maximum number of ports exposable
together by an internal matching covering every nonport.
Indeed a singleton exposure exists. Starting there, augment
the matching inside D-P until maximum, dropping the two
port edges at the ends of each augmenting path. This achieves
the upper bound. The same argument extends every singleton
exposure to a maximum one.

When h=1 use a marker. When h=3 take Gallai–Edmonds inside D-P.
Create negative vertices for P and its A part, and one positive
vertex per D component of this inner decomposition, adjacent to
its negative neighbors. Retain the port-to-supply edges.
The negative side has three more vertices than the positive
side. Free triples of ports here are exactly the maximum
exposures. Indeed a matching exposing three ports must meet
the deficiency bound in D-P, so its remaining ports consume
the exposed vertices of a maximum matching there. The converse
follows by expanding the inner components. Now add two positive
vertices joined to one another and to all ports. Matching them
together allows three exits. Using them on two ports leaves
one exit and realizes every singleton by the extension argument.
No other status is possible.

All new edges are blue. Put heights +1 on Q and the new positive
vertices, -1 on markers and new negative vertices, zero elsewhere.
Each treated site contributes -1 in total. Each of the b
untreated sites contributes zero. Every edge cost (one on red,
zero on blue) is between zero and its endpoint height sum.
The total height is n-(m-b)=r+b. Thus the
[signed-level algorithm](foldspan.md#3-signed-heights)
lists the totals and witnesses in the stated time. Recover
original matchings as in Section 1. The sampled construction in
Section 3 also admits this final step, leaving its selected sites
untouched.

For an example where the deterministic rules fall short, take m
pentagons, each connected port by port in cyclic order to its
private supply followed by the same four shared supplies.
Every nonempty marker set has surplus four. Each site can use
its private supply and either the first two or the last two
shared supplies. No shared name is compulsory. Any other site
can vacate its private supply for a spare shared name, and the
activated site can itself use three consecutive shared names.
Thus b=m at r=4 for these tests. With a red clique on the
supplies this is an actual Gallai–Edmonds instance. The example
does not preclude other deterministic rules.

## 7. Checks and scope

Run `python bladecore.py` with NetworkX, SymPy and
[foldspan.py](foldspan.py) alongside. The default `solve` uses
the deterministic rules. Passing a random generator requests
one sample instead. The checker compares occupied sets by direct
matching, tests the sharp family, and compares full spectra and
returned edges against exhaustive enumeration on small graphs.
These are finite checks, not a proof-assistant verification.

For the [ring host](ringcover.md#1-instance-and-model) undo the
odd subdivisions and instead count matched supply pairs. If p
pairs are used, the old internal ring total is sm-r/2+p for
rings of order 2s+1. Every ring there has a port satisfying
the first local rule. The
new approach also works with noncomplete interfaces, but it
does not preserve individual exit profiles. The missing step
toward deterministic FPT in r is to find a small sufficient
family in Section 3 without a generic rank specialization, or
to avoid selecting such a family altogether.
