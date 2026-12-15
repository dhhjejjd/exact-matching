# Deterministic localization with two levels of supply neighborhoods

In [bladecore](bladecore.md) the projected bivectors of odd
matching components have a basis of size at most binom(r,2).
Finding a basis there used random evaluation. Here we find a
polynomial-size **spanning set deterministically**, under a
condition on the ordinary marker graph. Neither the local size
of a component nor the number of its possible triples is bounded.

The main case is simple. If deleting **any r supplies** still
allows all markers to be matched, the construction applies.
It also allows groups of supplies with smaller local ranks.
In particular it removes the unbounded number of untreated
pentagons in the last example of [bladecore, Section 6](bladecore.md#6-local-rules-and-the-final-instance).

## 1. Statement

Use disjoint factor-critical sites with exit edges to a set Q of
n supplies. Assume that one marker per site, adjacent to all its
supply neighbors, can be matched simultaneously. Let m be the
number of markers and r=n-m. We want to preserve **all** sets
X of supplies that can be used when matching the sites internally
and to X, with no supply-supply edges. An unselected site will
have to use exactly one exit. For r<2 all sites already do.

For marker sets Z write

    s(Z) = |N(Z)| - |Z|,        d(i) = min_{Z containing i} s(Z).

The values d(i) are computable by minimum cuts as in
[bladecore, Section 5](bladecore.md#5-small-supply-surplus).
Call markers with d(i)=r high. Remove the high markers, retaining
all supplies. Each connected component of what remains has
supplies W and low markers I. This includes isolated supplies.
Let d_W=|W|-|I|. Require in each such block

    d_W <= r,    s(Z) >= d_W for all nonempty Z contained in I.    (1)

This too is polynomial to test. If all markers are high the
only blocks are isolated supplies. Hall's theorem gives the
equivalent deletion formulation above in that case.

**Theorem.** Under (1), in deterministic polynomial time we can
select at most O((r+1)^19) sites preserving all X. The bound is
deliberately loose. The algorithm needs only ordinary matching,
cuts, and enumeration of local triples and bounded-size patterns.
It does not test symbolic ranks. In general the selected sites
may change which exits serve a given set X.

**Exact Matching consequence.** Let T consist of the endpoints
of red edges. Apply Gallai–Edmonds to G-T. The odd D components
are sites, T together with the A part are supplies, and

    r = |T| - def(G-T).

First test existence of a perfect matching in G. For the resulting
marker graphs satisfying (1), all attainable red counts with
witnesses can be found deterministically in f(r) poly(input size).
Indeed retain the selected sites and replace all others by markers.
Give heights +1 to supplies, -1 to markers, zero elsewhere.
Only edges within T can be red. Thus every cost lies between
zero and the sum of its endpoint heights, and total height is
r plus the number selected. Apply [foldspan, Section 3](foldspan.md#3-signed-heights)
and lift by ordinary matching on the sites and the occupied
supplies, keeping all exterior edges. The selection step itself
is polynomial even with r variable. The final enumeration is FPT.

## 2. What must span

We recall the [exterior calculation](bladecore.md#2-a-common-exterior-algebra).
Use independent generic edge weights over the rationals.
Up to a nonzero scalar, the signed form of site i on supplies is

                         a_i exp(B_i),

with one-exit vector a_i and bivector B_i. In particular a_i B_i
is its three-exit form. Products of vectors and forms below are
exterior products. The entries of a_i on its marker neighborhood
are independent variables over the internal-edge field, up to
a change of coordinates. Each entry uses its own group of exit
variables, with nonzero linear coefficients by factor-criticality.
The triple form has a nonzero coefficient exactly when that triple
can be used. Distinct physical edge monomials justify this last
assertion. No implication from determinant support alone is used.

In the quotient V by the m marker vectors a_i, of dimension r,
write b_i for the image of B_i. If the b_i of the selected sites
span all b_i, the selection suffices. Indeed after multiplying by
the product of all a_i, one can replace the exponent sum by a
linear combination of the selected bivectors. This specializes
the form with indeterminates counting extra exit pairs at the
selected sites. Nonvanishing after specialization implies an
actual matching in the restriction. The other direction follows
from inclusion.

We use the following freedom of generic coordinates.

**Dense rows.** For any retained test set of high sites J,
when testing the generic rank of their b_i, one may allow all
other high marker rows to be arbitrary dense rows. Keep all low
rows and all variables of the sites J unchanged. One may also
use this rule when testing only images of low bivectors or
expressions in the supply labels and low data, taking J empty.

To verify this rule, the rank of the images of the unit vectors
in N(i) in V is d(i). Indeed it is

    |N(i)| - m + matching rank of the marker graph on Q minus N(i).

By Hall deficiency this is the minimum of
|N(i) union N(Z)|-|Z|, attained with i in Z. Thus for each
high i we can choose r supply columns within its neighborhood
independent in a quotient chart.

Start at the original generic point. Perturb the rows being
freed by independent dense entries times a formal parameter t.
Use a fixed nonvanishing pivot minor to write a quotient map
X(t) to r coordinates. For each freed row take its **original**
vector a_i and correct it just on its r chosen coordinates by

                   -X(t)_{chosen}^{-1} X(t) a_i.

We regard rows as column vectors in this formula. The correction
vanishes at t=0. All the corrected rows are supported on their
original neighborhoods and together with the fixed rows are
still independent, since they were at zero. They therefore give
exactly the perturbed kernel. The corrected rows can be realized
by the private exit variables of the freed sites. This lifts any
nonzero dense rank minor to supported rows, since the perturbation
is generic over the original field. The reverse rank inequality
is specialization. The argument concerns the rows that are freed,
not the three-exit forms of those sites.

Apply this observation also within each block using (1).
After just the low rows are factored out, we have

                       U = direct sum U_W,     dim U_W=d_W.

For expressions using high-site data and supply labels only, the
labels in each U_W behave as generic vectors in that space up to
a change of basis. Indeed dense rows give a generic quotient
kernel. A common change of coordinates per block does not affect
the ranks, since the subsequent quotient and the high rows
transform with the labels. Rank-zero blocks give zero labels.
If no high rows are held fixed the projection U to V can in
addition be taken generic. If some high rows are held fixed it
is generic **after** factoring out those rows. A triple of labels
is independent in U exactly when it uses at most d_W labels of
each block. This is also immediate from (1) and Hall.

## 3. One selection procedure for the high sites

Put R=binom(r,2), L=7R. The input to a round is a pool of high
sites, initially all high sites. Keep the original quotient
throughout, even for sites removed from the pool.

List every feasible triple of every pool site, retaining a site
index, three distinct supply labels in fixed order, and the
corresponding three block names. Test feasibility by trying three
physical exits and a matching on the remaining site vertices.
Omit triples dependent in U since their wedge there is zero.
Start separate lists for the equality patterns of the three
block names.

### Packing and branching

In a list some positions now have fixed block names and some
also have fixed labels. Initially neither is fixed. Whenever
a block name is fixed, all its occurrences are fixed by the
equality pattern. Fixing a label also fixes its block.
A record's remaining names are its unfixed block names, its
unfixed labels, and its site index. These three sorts are distinct.

* Stop an empty list or a list in which all blocks are fixed.
* Greedily pack records disjoint on remaining names. On reaching
  L records, call the pattern rich, keep the L witness sites
  for the output and stop this list.
* Otherwise remove the packed sites from consideration in this
  list and mark them as exceptions of the round. Every remaining
  record shares an unfixed block name or label with the packing.
  Assign it to a child fixing one such occurrence by position and
  value. Recurse. Choices can be made in any fixed order.

All lists are made from the original pool of the round. A site
marked elsewhere as exceptional can still participate. Let F
include all block names fixed anywhere by the recursion. Also
mark as exceptions all pool sites supported just on F and
rank-zero blocks. There are at most r|F| of these, since their
marker vectors are independent in U. Keep all exceptions for
the output. The survivors, meaning only the pool minus exceptions,
go to the next round. Rich witnesses may remain in the pool.

### An upper space for survivors

To each rich pattern assign a space of bivectors in V. Choose
one position from a block **not fixed** in the pattern as pivot.
Use the other two positions for a wedge, with the following
allowed vector spaces.

* A fixed label gives its line in V.
* A variable label in a fixed block W gives the image of U_W.
* A variable block gives all of V.

Take the span over these wedges and all pivot choices, then sum
over rich patterns to obtain P. This space serves only in the
proof. For instance when no blocks are fixed the space is the
whole exterior square. We use only patterns with an unfixed
block. The space depends on the fixed entries by position,
irrespective of the equality pattern among unfixed blocks.

For a surviving site i choose a linear functional on U zero
on the blocks F and equal to one on a_i, using its image in U.
Such a choice exists because some neighbor lies in a positive
block outside F, with independent exit variables. Contract the
form a_i B_i by this functional and project to V. The result is
b_i since the other term contains a_i. A contributing triple
must have a pivot outside F, hence it cannot have stopped with
all blocks fixed. It arrives at a rich pattern, and the surviving
wedge is in the indicated space. Therefore every survivor is in P.

### A lower bound from the witnesses

We show the b_i of the kept rich witnesses of this round have
rank **at least** h=dim P. At this stage we do not assume they
belong to P.

Use generic block labels and a generic projection U to V as
justified in Section 2. Choose h generating wedges of P forming
a basis, recording the rich pattern and pivot for each. In
variable positions one may use fresh formal generic vectors
of the specified space, different for every occurrence.
Indeed a nonzero minor for some choices remains nonzero on
independent generic choices. No such choice has to be computed.

For each generating wedge take one record from its rich packing.
Avoid all prescribed fixed names of all h patterns with the
record's remaining names. Also avoid all earlier remaining
names, including sites. This is possible. Each pattern has at
most six block and label names, and at most seven names with
its site. Counting fixed names for future and current patterns
and all names for earlier ones excludes at most
7(h-1)+6 records in a disjoint packing. Thus the selected sites
are distinct, variable labels in fixed blocks are fresh, and
every variable block belongs to just one chosen record and
is outside the prescribed fixed blocks.

Hold only these h high sites fixed and free all other high rows.
At each chosen site keep just three exit edges witnessing the
chosen triple, setting its other exit variables to zero.
Its one-exit vector is a linear combination of those three
labels with nonzero pivot coefficient. Its three-exit form is
a nonzero multiple of their wedge. The latter assertion uses
the actual internally completable triple. Now quotient by the
h one-exit vectors. Within each pivot block the labels used
there are independent by the triple test in U. We can thus
eliminate one pivot direction per record, leaving every fixed
block intact and the other variable-block labels jointly
independent modulo the fixed blocks. This works also when
two or three positions of one triple share its pivot block.
In the quotient each chosen bivector is a nonzero multiple of
the wedge of its two nonpivot labels, by contracting the triple.

The remaining dense projection sends the independent fresh
directions to generic vectors of V. On the fixed blocks it
acts as an unrestricted generic map. In particular fresh labels
in a fixed block give generic vectors in its image, jointly
with the prescribed fixed labels interpreted there. One can
see this by using independent generic coordinates for all labels
in that block before projection. The minor chosen for the h
wedges therefore survives. This is a rank lower bound by
specialization, and Section 2 returns it to the original system.
Nothing requires the original b_i to be simple wedges.

### Ending the rounds

Let P_0 be the whole exterior square and P_j the upper space
in round j. The rich witnesses of round j are survivors of
round j-1 when j>1. Thus their span lies in P_{j-1} and has
dimension at least dim P_j. Dimensions never increase. In at
most R+1 rounds some two consecutive dimensions agree.
The witnesses then span P_{j-1}, covering the entire pool
entering round j. All earlier exceptions are kept. This proves
the procedure without knowing which dimensions agree. It is
safe to stop on an empty pool, on unchanged successive formal
patterns, or if no exception was removed. In the last case
all this round's witnesses themselves belong to P_j.

Depth is at most six since each branching fixes a new entry.
The number of children per node is O(L) by maximality of the
packing and the constant number of positions. There are O(L^6)
nodes and O(L^7) witnesses, exceptions from packings and fixed
block names per round. Including the final exceptions and
rounds, O((r+1)^17) sites suffice. All operations are polynomial
even for variable r. The constant depth is important here.

## 4. The low sites

In each block first ask whether some low bivector is nonzero
in its own quotient U_W. This is the one-triple matching test
of [bladecore, Section 4](bladecore.md#4-a-deterministic-test-using-one-triple)
within the block. A zero there remains zero in V.

If R distinct blocks have nonzero bivectors, take one such
site per block and stop. They span the entire exterior square
after generic projection. Indeed on each direct summand choose
a map taking its bivector to a nonzero multiple of a different
coordinate wedge, by projecting to two coordinates with nonzero
coefficient. The combined map has rank r and certifies full
generic rank. The dense-row argument applies to the high rows
alone, leaving all low data untouched.

Otherwise there are fewer than R live blocks. Within each use
Section 3 on its local markers, with local parameter d_W and
individual supplies as singleton blocks. Condition (1) makes
every local marker high for this call. A local spanning set
still spans the local bivectors after projecting to V. Keep
these sets in addition to the high-site output. This proves
the stated bound by multiplying the high-site bound
of Section 3 by at most R+1.

## 5. Checks and limits

Run `python petalspan.py` with [bladecore.py](bladecore.py),
[foldspan.py](foldspan.py) and NetworkX. The program checks the
hypothesis by cuts. Outside the stated class it safely keeps all
sites, with no bound in r alone. Tests compare all supply masks
on small systems, exercise the independent-block shortcut and
a packing with no fixed names, and compare red totals and lifted
witnesses with enumeration. Two larger tests use sampled masks,
including variable labels in a shared rank-two block. The
algorithm itself is deterministic. These are finite checks,
not proof-assistant verification.

For example, give each pentagon one private supply and the
same four shared supplies, one supply edge per port. Every
nonempty marker set has surplus four. The number of sites
left whole by the earlier local tests can be arbitrarily large
while this selection has a bound independent of their number.
For a genuine second level, put t singleton sites on a common
set of t+2 supplies, each seeing the entire set. Add t triangles
each seeing its own private supply, one common extra supply,
and two distinct names from the first set at its remaining
port. The first block has rank two and the high system has
rank three.

The unresolved case includes overlapping constraints within a
low block whose internal marker exposures are not uniform.
The selection proof needs fresh variable labels to behave
generically there. Even a localization theorem for unrestricted
marker graphs would still leave the parameter dependence in
the final matching algorithm.
