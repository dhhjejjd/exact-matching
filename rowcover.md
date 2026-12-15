# Keeping representatives for colored matching across vertex cuts

We give a deterministic algorithm for all attainable red counts
and one perfect matching per count. A partial matching can leave
many different sets of vertices exposed. We keep enough sets to
serve every possible outside request. Different requests can use
different representatives.

## Result

Use an undirected red-blue graph on n vertices. Both colors may
occur on a pair. Supply a rooted binary tree on the vertices.
Each node gives a shore S consisting of its leaves. The rows are
the vertices of S. The slots are pairs (v,c) of an outside vertex
and a color. Row u sees (v,c) if uv has color c.

Suppose that at every shore the rows can be partitioned into at
most b groups. In one group G let D be the union of its slot
neighborhoods. Require that

    every t rows of G together miss fewer than t slots of D.      (1)

Equivalently the absent entries inside G by D contain no t by t
rectangle. There is no requirement to see slots outside D.
Groups and slot sets can differ at every node. Neither missing
degrees nor the number of distinct neighborhoods are bounded.

**Theorem.** Given the groups, all counts and witnesses take
deterministic time n^O(bt). Given only the tree and bounds, time
n^O(b^2 t) suffices. Here b,t are positive. These are polynomial
bounds for fixed parameters. They are not FPT bounds in b,t.

The whole graph can have arbitrarily large bipartite holes.
Compare [the STACS 2024 dense-graph results](https://doi.org/10.4230/LIPIcs.STACS.2024.33)
and the [single-color patch method](slotpivot.md). Here the
assumption is local to a hierarchy of colored cuts. The last
section separates the number of representatives from the number
of distinct transversal matroids, even on every choice of tree.

## 1. A small certificate at a single cut

For one group suppose r rows X admit a bijective matching to r
requested slots B. It is enough to consider requests with distinct
outside vertices. We will keep r fixed. There exist sets P in X
and F in G minus X of total size at most 5t such that **every**
r-set containing P and avoiding F also matches B.

For r < 3t take P=X. Otherwise include any 3t rows Z of X.
Fix a matching of X to B and write R(K) for the partners of
K contained in B, meaning the rows paired to those slots.

First make every set of fewer than t slots in B matchable to
the included rows. Start with an empty marked slot set L. If
some such set fails, take a Hall-deficient subset K with fewer
than |K| neighbors in Z union R(L). Replace L by L union K.
K is not contained in L. The partners of K intersect L already
account for |K intersect L| distinct neighbors. None of those
partners can contribute to the new neighbors in Z, since if in
Z they were neighbors of L. Hence

    |N_Z(K) minus N_Z(L)| < |K minus L|.

Throughout, the neighborhood in Z of a nonempty L has size less
than |L|. At the first time |L| reaches t it would be at most
2t-2, leaving at least t rows of Z missing all of L, contrary
to (1). Thus the procedure ends with |L| < t. Take P to be
Z union R(L).

Next consider all inclusion-minimal subsets of G of size below
t that fail to match into B. Let T be their union. We have
|T| < t. Indeed add these sets K one at a time when they add a
new row. Each has fewer than |K| neighbors in B, and its
intersection with the previous union is a proper subset, hence
matchable. The same strict increment bound holds for the union's
neighborhood in B. At the first size at least t the union would
have at most 2t-2 rows, leaving t slots of B missed by all those
rows. This again contradicts (1). Set F=T minus X.

Take any r-set X' meeting the two requirements. Every set of
fewer than t slots matches into X' by P. Every set of fewer
than t rows in X' matches into B, since a minimal failure would
be in T and thus in X. A failure of a full matching gives an
empty rectangle between a row subset and the complement of its
neighborhood, with side sizes summing to more than r. A side
smaller than t would itself violate one of the two small-set
tests. Two larger sides violate (1). This proves the certificate.

Two refinements used in the code follow directly.

* For t=2 four bits suffice. If r>=2 take two rows. They miss
  at most one slot jointly, so add its original partner if needed.
  At most one row misses all of B. Forbid it. This handles the
  only possible small failures, isolated vertices. For r=1 take X.
* If each row and slot in the group misses at most delta entries
  of the opposite side, r>=2 delta needs no bits. In any empty
  rectangle with both sides nonempty each side has size at most
  delta. Smaller r always admits the trivial r-bit certificate.

The certificates are existential. The algorithm does not guess
which slots will actually be requested.

## 2. Linear algebra that preserves requests

Within a bucket fix the number of exposed rows in every group
and the red count already used. Represent an exposed set X by
the vector indexed by subsets K of at most d rows, with entry
one if K is contained in X and zero otherwise. Retain any
rational row basis, keeping actual partial matchings.

A product of at most d factors x_i or 1-x_i on the binary row
indicators evaluates by a linear functional on this vector.
If some candidate satisfies a conjunction of this many membership
and nonmembership conditions, a retained candidate does too.
Otherwise that functional would vanish on the entire span.
More generally the argument works for any degree-d polynomial
which is nonzero at the original candidate and vanishes on all
candidates unable to serve the given request.

For an outside matching, partition its requested slots according
to the groups of their original row partners. Apply Section 1
to each part. Their combined certificate uses at most 5bt bits.
A retained candidate satisfying it can serve all parts since the
slot sets are disjoint. We do not need one candidate to work for
every outside matching. The same argument works for two disjoint
lists of rows with separate requests, using the sum of the degree
bounds and keeping the two sets of group sizes.

The number retained per bucket is at most the sum of binomial
coefficients through degree d. One can avoid constructing the
features. The Gram entry for X,Y is

    sum_{j=0}^d binom(|X intersect Y|,j).

Column pivots of this exact rational Gram matrix select the
required basis since the kernel is the kernel of the transposed
feature matrix. Entries have O(n) bits. Neither coefficients of
a signed matching polynomial nor counts of distinct matchings
are obtained by this step.

## 3. Implementing an arbitrary binary join

At a node store internal matchings, indexed before reduction by
their exposed rows and red counts. A leaf leaves one vertex
exposed. The invariant is that any completion to a perfect
matching can be served by a stored matching with the same
internal count, preserving every edge wholly outside the shore
and the exact set of outside vertices and colors requested
across the cut.

At a join with child shores A,B first replace the A part of a
given perfect matching by a child representative, then the B
part of the resulting matching. The second replacement preserves
all internal edges of A. We need only process pairs of stored
matchings. A direct enumeration of matchings between their
exposed sets could still be exponential. The following intermediate
reduction avoids that enumeration.

Fix a pair with exposed sets U in A and V in B. Process U in a
fixed order. For each next u leave it for the parent exterior,
or match it by an available color to one still unused v of V.
After each step keep two lists of rows:

1. already processed and skipped rows of U, to be matched only
   to the exterior of the parent,
2. still unused rows of V, to be matched to unprocessed U or
   to that same exterior.

Use the two-list reduction, keeping sizes by **child** groups
and the running red count, with degree at most 10bt. The first
list uses the A cut and the second uses the B cut. The possible
requests are subsets of their original slot sets. In particular
the identities of all unprocessed U vertices are still fixed.

In any successful continuation the two lists have disjoint
outside requests. Replacing them jointly preserves all those
vertices and colors. Future edges from unused V to unprocessed U
can simply be taken when their U ends are reached. The other
future choices remain unchanged. This proves the intermediate
invariant by induction. Discarding a state when the number
already skipped exceeds the exterior size, or when the combined
list size exceeds that size plus the number of unprocessed U,
is safe by counting available partners.

At the end combine the two lists and pool candidates across
child pairs. Reduce again with the **parent** groups. This
establishes the node invariant. At the root only an empty
exposure can survive. Every retained answer is an actual
matching, and the invariant preserves every attainable count.

There are at most (n+1)^(2b+1) intermediate buckets per pair
and n^O(bt) retained records per bucket. Each transition tries
at most 2n+1 choices. The node tables, child pairs and all exact
linear algebra therefore fit the stated bound. Cases with many
disjoint independent choices can now forget them when their
requests coincide, even when many partial endpoint profiles in
[crossprofile.md](crossprofile.md) would be distinct.

## 4. Recovering groups at a cut

Guess the actual members of each group of size below t. Keep
these groups separate. For each remaining group guess t of its
rows. By (1) the union of their neighborhoods misses fewer than
t slots from its true D. Guess those extra slots too. This
requires n^O(bt) trials. For a correct guess, assign each remaining
row to a smallest guessed large-group D containing its neighborhood,
breaking ties arbitrarily. Drop empty groups.

Among b(t-1)+1 rows assigned to a common D there are t from
one true group with envelope E. Their union has size at least
|E|-t+1 and lies in D. Each could have chosen E, so |D|<=|E|.
Hence fewer than t slots of D are missed. Thus the reassigned
partition satisfies (1) with threshold b(t-1)+1. Verify this
weaker condition directly by enumerating row subsets, using
the actual new unions. Accept any passing trial. This is done
independently at each cut. The runtime with the larger threshold
is n^O(b^2 t). No layout search is claimed.

## 5. Why matching every outside request with the same state can cost more

A natural alternative labels each exposed set by the transversal
matroid it presents on colored slots. Its independent sets are
the slot sets matchable to distinct exposed rows. For a full-rank
presentation a canonical maximal presentation is computable via
[Bondy's formula, Lemma 6.2 here](https://arxiv.org/pdf/math/0403337#page=16).
Even equality of just the full-size physical requests, with
distinct outside vertices, can leave superpolynomially many
classes. The following separation applies to grouping by exact
request equality. It is not a lower bound for all algorithms.

Let q be a sufficiently large odd prime, N=q^2+1. Use four classes
A,B,C,D of size N. In A use the affine points over the field
of order q and one extra vertex. In B use the lines y=ax+b
and one extra vertex. Make A and B blue cliques. Put in every
red A-B edge except point-line incidences. Put all blue edges
between C and D and from A to both C and D. There are no other
edges. The graph is connected and has large independent sets.
Every shore satisfies (1) with b=4,t=2 by the four classes:
two points share at most one line and two lines at most one
point. The two extra vertices have no missing cross edges.

Every binary vertex tree has a shore S containing between 2N/3
and 4N/3 of the A,B vertices in total. Descend from the root
to a child with more than 4N/3 while possible, then take a
heaviest child by this count. Interchange the roles of points
and lines if necessary so that at least N/3 vertices of the
first class are inside and N/3 vertices of the second are
outside. Write P and Q for the first and second classes in
this orientation.

There are Omega(q^2) inside rows of P each missing at least q/8
outside red slots of Q. Indeed for a random ordinary row the
number of incidents in the outside ordinary columns has mean
at least q/4 and variance at most q. Each column hits with
probability 1/q and two columns have nonpositive covariance by
the common-neighbor bound. Chebyshev excludes at most 64q
ordinary rows, also in the reversed orientation.

Take k the largest even integer at most q/8. Let alpha be the
parity of the number of Q vertices inside and beta the parity
of the number of P vertices outside. Set r=k-alpha-beta.
Choose r of the high-missing rows as X. Exclude choices all
incident with any single ordinary column. This discards at most
q^2 binom(q,r) choices, leaving n^Omega(sqrt(n)) sets for
n=4N by the binomial estimates with r=Theta(q).

Each X is realized at total k and the same internal red count
alpha. Take alpha internal red edges away from X and beta
external red edges, then match X to distinct remaining outside
Q vertices in red. The choices exist by the two large shores
and at most q omissions per vertex. The remaining parts of
each clique on each side have even size and pair internally
in blue. Use a fixed blue bijection C to D for all X, giving
the same additional exposed rows.

For any candidate row i choose r outside Q slots it misses,
all tagged red. They cannot be served by X if i belongs to X.
Otherwise every row of X misses at most one of those slots,
and no slot is missed by all of X. Hall's condition follows.
Append the fixed crossing requests from the C-D bijection.
Only P rows can serve the r red slots, so these full requests
distinguish every pair of sets X. The row-basis algorithm has
polynomial time on all these layouts.

## Checks and scope

Run `python rowcover.py` with SymPy. It implements the supplied
partition algorithm and group recovery. It checks the hole condition, computes
exact Gram pivots and returns actual matchings at all attainable
counts. Tests compare 103 graphs against a separate subset
recursion, repeating eight using recovered groups. The last test
uses incidence holes of order three plus two special vertices
and exercises positive-degree compression. Direct checks on the
70 four-subsets of eight elements cover all membership patterns
through degree three. The asymptotic separation is proved by
hand. No formal verification
or general polynomial bound on the parameters is claimed.

