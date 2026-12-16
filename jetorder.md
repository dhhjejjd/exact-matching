# Linear order of cancellation after simultaneous root and rank tests

A feasible coefficient can vanish even when all nonzero roots of a
matching-covered Pfaffian are simple. How many edge derivatives would
it take to see the coefficient at a point with much stronger guarantees?

**Theorem.** Fix r≥2. For every m≥2 there is a simple connected
matching-covered bipartite graph on N=O((r+1)m+(r+1)²) vertices,
of maximum degree three, with its red edges an induced matching.
There is one assignment of nonzero rational edge scalars with all
the following properties.

* In **every** matchable graph obtained by at most r deletions of
  vertices or edges in total, both extreme red counts survive. In
  this entire list, after removing powers of z, each supported
  component Pfaffian has simple roots, none at 1. Distinct supported
  edge sets give relatively prime polynomials.
* A specified full basis of the single-input deletion rows survives.
  For a fixed outgoing basis row there are m feasible exchanges
  whose determinant polynomials vanish to orders **1 through m**.
  The same orders occur at m consecutive feasible counts of the
  graph's own Pfaffian.
* The scalar assignment also preserves the numerical ranks of
  [pencil](pencil.md) for all input sets of size at most r/2 and
  all eligible omissions. Section 6 includes mixed omissions.

Order k means that every ordinary partial derivative of total order
below k vanishes and at least one of order k is nonzero, in the
**original edge variables** over characteristic zero. For fixed r
the largest order here is linear in N, sharp in order of magnitude
for coefficients since their total degree is N/2. Taking r=m gives
order Ω(√N) while tolerating Ω(√N) deletions at the same point.

This strengthens the single-polynomial example in [rootsafe](rootsafe.md).
It limits deductions from these guarantees at a point. It does not
rule out deliberately choosing a different point or using directional
information beyond low-order derivatives. No lower bound for Exact
Matching algorithms follows.

## 1. A cyclic assignment graph

Give each edge an independent scalar and multiply it by z if red.
Use the bipartite determinant, equivalent up to sign to the Tutte
Pfaffian. Set

    L=m+1,   s=4r+6,   a=2r+2,   n=m+s,   d=n−1+sL.

Arrange n labels cyclically, first m ordinary labels 0,...,m−1
and then s reserve labels. Each has a left and a right hub.
Add red edges from each left hub to the next s right hubs, offsets
1 through s. Call these jumps.

An odd path between opposite hubs is selected when it uses its
odd-numbered edges, covering the two hubs. Otherwise it uses its
even edges. After removing the common even-edge product it acts
as a single entry with scalar the odd/even product ratio, sign
(−1)^((length−1)/2), and exponent the difference of the two costs.
This follows by eliminating its internal pairs or comparing
determinant permutations. Use private interiors throughout.

* At each ordinary label i use 2a paths of length three between
  its hubs, grouped in pairs. In each pair one path is blue and the other
  has just its first edge red, starting on the left. Call these
  the light and medium paths. Their effective entry is A_i+B_i z,
  with A_i and B_i sums of the respective signed gains.
* At each reserve label put one path of length 2L+1, red precisely
  on the even edges. It contributes L red edges when unselected
  and zero when selected.

Call the graph G. On the jump board the neighbors of a nonempty
row set S number at least min(n,|S|+s−1), since each extra cyclic
offset expands any proper union by at least one. In particular
there is a jump matching after deleting any one row and one column.
Every jump and diagonal option is supported. The graph is connected.

Write p for the determinant of G. Below degree L all reserve paths
must be selected. The remaining jumps are strictly forward on
ordinary labels, so none occurs in a permutation. Consequently

    p mod z^L = unit times ∏ᵢ (A_i+B_i z),                    (1)

where the unit is independent of z and is nonzero for nonzero
scalars. Impose the sole relation B_i=0 at each ordinary label,
with all other gains generic. These are independent linear equations
in disjoint groups of gains. Each gain can vary through one private
edge, and there are at least two medium paths per group.

For 0≤k≤m the coefficient in (1) has order exactly k. Its terms
in the B_i are distinct squarefree monomials of degree k with
nonzero coefficients from the A_i. The B_i are independent local
coordinates transverse to the imposed equations. In particular
every one of these counts is feasible before specialization.

## 2. A surviving basis and prescribed exchanges

Take x the left hub at 0 and b,c the right hubs at 0,1. Denote by
q_i the deletion determinant for x and right vertex i. Every q_i
has degree at most d: each red edge except the sL internal reserve
edges uses a left hub other than x. The polynomial q_b has nonzero
constant term. Both q_b,q_c attain d by jumps. These statements
survive B_i=0 at generic remaining gains. For the constant term
use the light choices and for the leading terms the distinct
all-jump monomials.

Moreover q_b and q_c stay coprime. On each punctured board the
jump expansion still gives strict Hall for proper nonempty sets.
All remaining diagonal options are supported. With B_i=0 compress
each surviving ordinary diagonal to one independent light sum and
each reserve diagonal to its independent gain times z^(−L).
The resulting determinants are irreducible in the gain variables
with z inverted. Indeed the generic determinant on connected
matching support is irreducible by vertex multigrading, and these
substitutions are invertible changes of variables using one light
gain per sum. The two determinants depend on different jump sets.
Thus they share no factor away from zero, also over the gain
function field by localization. At zero use q_b.

Use the construction of [gaprank](gaprank.md) directly with these
two rows, without mixers. Add a right vertex t joined to x in blue.
Attach paths of lengths 4d,6d,6d at t,b,c respectively, with odd
edges red and even edges blue starting at the attachment. Join
a new left input y to all three far ends in blue. Call this H.
Choosing the end at t permits every matching of G. Choosing either
other end uses xt and the respective deletion. This covers all
edges and both phases of every path.

After deleting y, deletion at position 2j on t,b,c respectively
gives, up to nonzero scalar factors,

    z^j p,     z^j q_b,     z^j q_c.

This follows by forcing the prefix and suffix, counting the
attachment as position zero. Odd positions give zero. Remaining
old rows are zero or scaled q_i. All degrees are at most 4d.
On both b and c keep the shifts 0,...,d−1 and 2d+1,...,3d.
They span exactly the hyperplane missing coefficient 2d:
the low 2d rows are a Sylvester basis by coprimality and the
other 2d are a disjoint translate. Add shift d on b to obtain
a full basis. Its determinant stays nonzero.

Replace this last row by shift 2d−k on t. The exchanged determinant
on columns 0 through 4d is, up to a scalar monomial and sign,

    Res(q_b,q_c)² [z^k] p.

Expansion along degree 2d proves the identity. The full determinant
of H at degree 2d+k also gives a nonzero scalar times [z^k] p,
since the other two choices at y cost at least 3d and k≤m<d.
This proves both order claims before splitting.

## 3. Splitting and the coordinates used below

Replace every vertex except y of degree h by a blue path on 2h−1
vertices. Its odd positions are ports for its h incident edges,
one each. At ordinary hubs place any extra attachment first,
then one light-medium pair, then **all jumps**, then the remaining
pairs. Use the same pair order and light first on both shores.
Other port orders are arbitrary. This is the final graph.

The degree bound, induced matching, connectivity and matching coverage
follow as in [gaprank §Degree reduction](gaprank.md#degree-reduction-without-increasing-the-rank).
An intact path uses exactly one port. Deleting a port forces none,
so take one port of each named row. Deleting an even position
uses two ports. Drop one of the two external edges at this doubled
vertex to obtain an ordinary deletion after y. Drop a blue one
if possible. Two red edges can occur only at an old hub of G,
and the opposite deleted vertex then lies in G, giving degree
at most d before adding one. Thus the full rank bound persists.

Use vertex scalings to make all internal port edges one. Equivalently
absorb the forced internal products into external edge gains.
In bipartite determinant order include a sign (−1)^j at the
zero-based j-th port: expanding on the unique externally used
port skips j earlier vertices on that shore. The internal
incidence block with that port removed has determinant one in
path order for unit edges. Thus the port signs can be absorbed
independently at both ends, as done in the code.
These changes use only nonzero scalars and are invertible when
the original internal scalars are retained as parameters. The
named determinants and full Pfaffian change by units. This
preserves orders of vanishing, since this is an invertible
monomial coordinate change on the torus. The number of vertices
is linear in the size of H, giving the claimed bound.

There is also a finite version. Changing **any fewer than k edge
scalars** arbitrarily keeps the indicated order-k coefficient and
exchange determinant zero. For nonzero changes this follows from
(1) and the resultant formula: after undoing port scalings, each
B_i uses only its own path variables and port scalars at its two
hubs. These sets are disjoint across labels. Fewer than k of the
B_i can become nonzero. Polynomial identity in the varied entries
extends the conclusion to changes setting some scalars to zero.

For analyzing damage, regard x,b,c as ordinary hubs, and t and y
as two extra hubs. All other old vertices of degree two internal
to links have just lengthened those links by two blue edges each.
Each link between hub paths is still odd. Its gain is still a free
parameter: normalize by internal vertex scalings to leave one
variable on one odd edge. The medium relations in these coordinates
are the sums of the medium gains, with a common sign per label.
Indeed switching between two medium links gives an alternating
cycle made of two equal odd paths and the port intervals between
them. The numbers of port steps between the options are equal on
both shores, so half the cycle length is odd. The relative sign is
plus. The same applies to adjacent paired light and medium links.
Use this normalization also on subgraphs. A frozen edge contributes
only a scalar and a power of z.

## 4. Endpoints after arbitrary damage

Delete at most r vertices or edges, keeping a matchable graph.
Breaks in an odd link leave path pieces. In a matching, a remaining
piece incident to just one hub forces by parity whether it covers
that port. Internal pieces must match internally. Remove these
forced pairs. A link with a lost endpoint is treated in the same
way. In particular losing just a terminal of an intact odd link
does not force coverage at its opposite end.

On each remaining hub path, an interval from port to port needs
exactly one selected external link, an even interval needs none,
and an interval with two nonport ends is impossible. This follows
by parity and the odd gap between two used ports. The vertex y
when present and free requires one link. Consequently the choices
are perfect matchings on a smaller bipartite multigraph of active
intervals, with distinct labels for the available intact links.
All the interior completions are unique.

Call a board interval good if it contains all original jump ports
of its hub, whether or not the links still work. On either shore
at most r original board hubs lack a good interval, and there
are at most 2r active board intervals that are not good. Indeed
each edit internal to a hub path breaks at most one interval.
An edit internal to a link or on a link edge can force removal of
at most one port on each shore. With j such disruptions at a hub
there are at most j+1 intervals, and an undisturbed hub has just
its original good interval. At most r individual jumps between
good intervals are broken.

In a maximum matching by red count, freeze the choices at the
extra hubs t,y and at all nongood board intervals. Among the
remaining good intervals at most 3r+2 labels per shore are missing:
at most r initially, at most 2r matched to nongood intervals and
at most two matched to extras. The remaining shores are balanced.
They admit a jump-only perfect matching. To check Hall for a
nonempty row set S, if it contains clean rows (no broken outgoing
jump), use their cyclic expansion, with at least |S|−r clean
rows, and discard missing columns. If their original neighborhood
is full this suffices immediately. Otherwise the lower bound is
|S|−r+s−1−(3r+2)≥|S|. If all are hit, one row has lost at most
r−|S|+1 jumps, leaving at least s−(r−|S|+1)−(3r+2) neighbors.

This replacement cannot lower the maximum. Relative to idle links
each jump contributes one, an ordinary diagonal at most one, and
a reserve diagonal −L. In particular it avoids any medium choice
between two good intervals. At a minimum, whenever all medium
choices at a label are available between the same two intervals,
a light alternative is also available and strictly cheaper.
Indeed the first and last medium ports bracket the jumps and
the intervening light options. Fewer than a−1 links can be damaged.

Here is why these extremal witnesses survive the signed substitution.
Group terms by all chosen nonmedium links, whose independent gains
distinguish the groups. In each group the remaining choices separate
by ordinary label: the uncovered intervals there must be matched
by medium links. The signs factor up to a common sign, by taking
the permutation on each remaining block separately (or comparing
disjoint alternating cycles). At one label this gives a nonzero
multiaffine homogeneous polynomial in its medium gains of degree
equal to the number of chosen medium links. Distinct choices have
distinct monomials. Such a polynomial can vanish modulo the sum
of **all** medium gains only in degree one with all options present:
a multiple of this sum has individual degree at most one only
when the quotient is constant. In that case all options join
the same two uncovered intervals, which must both be good by
the port order. The extremal witnesses just constructed avoid this
case at either end. Within each group the degree in z is fixed,
so its surviving terms certify the endpoint. Since supported
factors multiply, their individual endpoints also survive.

## 5. Distinct roots across the entire list

We detail this step because endpoint survival alone does not
exclude accidental common roots. Work in the polynomial ring in
the free gains with z inverted. A nontrivial supported component
contracts to a connected matching-covered component of the
interval multigraph. Up to an overall sign and powers of z
its polynomial is a determinant with one variable per link,
signed and scaled by its z power. Eliminate internal pairs of
links, then expand each interval as in Section 3. The local
port cofactor signs are fixed per link (the port index now
starts at the beginning of the surviving interval).
Forced edges outside the varying choices form isolated matching
components. Within an active interval the portion between the
first and last supported ports is connected by supported edges
since both extreme port choices occur. Thus contraction neither splits
nor joins nontrivial supported components.

Consider any two such factors, possibly from different damaged
graphs. For each ordinary label choose **one common pair** whose
two links, four ports and joining port segments were untouched
in both experiments. This is possible as a>2r and those local
pieces are disjoint for different pairs. A forced use from another
link cannot consume one of these ports, which have only their own
links. Hence in each interval graph the two options are parallel
or both irrelevant. They are supported together or neither is.

Eliminate the chosen medium gain by its sum relation. In a
determinant containing this pair, its effective entry becomes the
chosen light gain minus z times the sum of the other medium gains
at that label, up to a common sign. This substitution into the
light gain is a triangular automorphism with z inverted, **the
same for the two factors**. Thus for comparing the determinants
we can drop the chosen medium option in both and undo the common
change of variables. The remaining multigraph stays connected
and matching-covered since a parallel option remains. Its
determinant is irreducible by multigrading at the interval
vertices and scaling the independent link variables by Laurent
units. This argument also works if only one link remains.

For clarity, distinct original nontrivial supported edge sets
cannot become associates this way. The monomials in link gains
recover the family of selected link sets, and the dropped option
can be reinstated wherever its light partner occurs. At each
original hub, read the supported link labels in port order. A
prefix has constant cardinality in all these selections precisely
at a boundary between active interval groups: each group selects
one, and a cut inside a group allows choices on both sides.
Thus the grouping is recovered even for several intervals of
one original hub in the same component. The supported internal
edges run precisely between the extreme supported ports in each
group. A varying link includes its entire path. This recovers
the original component (at y there is only one group). Only
isolated fixed edges were ignored, and their normalized factors
are units.

Localizing further to the function field of the free gains keeps
all positive-spread primes distinct by Section 4. Characteristic
zero gives simple roots. At z=1 the same change of variables
remains invertible, so no factor vanishes there identically.
There are finitely many tests, including the two board cofactors
of Section 2, and nonzero scalar requirements. Their nonempty
open conditions have a common rational point, by avoiding the
zeros of the product of their defining polynomials. This is an
existence argument, not a claim about which point the algorithm
of rootsafe will choose.

## 6. Simultaneous ranks

Use [pencil](pencil.md), [axes](axes.md) and [detbasis](detbasis.md).
Put A=A(1), T=A⁻¹A₁ for the red part A₁. Let f(S) be the dimension
of the invariant span generated by A⁻¹E_Y and E_S under T. For
q=|Y| and j members of S with both colors into V minus Y, the
constructed point preserves f(S) whenever

    2q+3j ≤ r.

Indeed, eliminate the Y rows in the polynomial module for f(S).
Eligible columns in S only divide out a known endpoint factor.
For each mixed site use separate blue and red columns as in
axes §1. In any maximal minor, each retained mixed red column
has at most one entry since the red edges form a matching.
Expand these forced entries, say h≤j of them, or take zero if
they conflict. Up to powers of the two endpoint factors, what
remains is an ordinary square submatrix of the original pencil,
missing q+h rows and q+h columns, with at most j red edges
suppressed for the retained blue columns. Suppression here is
directional. After bipartite block permutation each of the two
determinant blocks separately sees ordinary undirected deletions:
it uses only one orientation. Unbalanced blocks give zero.
Each balanced block uses at most 2(q+h) vertex and j edge deletions.

The endpoint valuations and the common nonendpoint factors of
all these products are therefore preserved by Sections 4–5,
including multiplicities. Under z=(t−1)/t there is no loss at
infinity since z=1 was avoided. Thus the gcd degree in the module
calculation and f(S) survive. Taking S eligible gives the stated
projection ranks. Taking also one additional mixed site gives
the one-extra-row formula of axes whenever 2q+3≤r.

## Checks

[jetorder.py](jetorder.py) uses Python with NetworkX, SciPy and
the local modules it imports. It checks the low coefficients under
a transverse perturbation for m=2,4,7. For m=2,4 it also verifies
the Sylvester block rank, builds the actual split graphs and
compares sparse signed elimination at three points with the
contracted formulas for the full determinant and selected rows.
On damaged samples it checks nonvanishing at one against ordinary
matching. On a further list for m=2 it extracts supported components
by alternating strong connectivity, computes extrema by weighted
assignment and checks the interpolated factors for endpoints,
simplicity and pairwise separation. These finite-field tests do
not certify the general theorem. There is no proof-assistant
verification.
