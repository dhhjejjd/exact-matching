# Exact Matching from the semi-ladder index of the missing blue relation

Let B be the Boolean blue adjacency relation on two copies of the
vertices of a simple graph. A vertex is not adjacent to itself.
Assume there are no s ordered pairs satisfying

    B(x_i,y_i) = 1,      B(x_i,y_j) = 0 whenever i < j.        (1)

This is a bound on the semi-ladder index of the **complementary
relation**, using the order convention of
[Fabiański et al., STACS 2019](https://drops.dagstuhl.de/storage/00lipics/lipics-vol126-stacs2019/LIPIcs.STACS.2019.27/LIPIcs.STACS.2019.27.pdf#page=4)
up to reversal. The same bound holds on transposing. Names are
distinct on each side of a pattern, but may recur across sides.

**Theorem.** Given such a bound, a perfect matching with exactly k
blue edges can be found or ruled out in deterministic f(s) poly(n)
time. Red edges are arbitrary. No blue decomposition is required.

For example, if p oriented patches cover the blue edges and each
patch has no empty d by d rectangle, a pattern of length 4pd would
use at least 2d pairs in a common patch and orientation. Its first
d rows and last d columns would give a forbidden rectangle.
This recovers the joint parameter conclusion of [slotpivot.md](slotpivot.md).
The new proof uses a local search on entire perfect matchings.

## 1. Paired deletion slots

In an arbitrary graph H choose distinct names from t lists, one
per slot, leaving a perfectly matchable graph after deleting them.
Some disjoint pairs of slots have binary compatibility requirements,
each excluding (1) with its own compatibility relation in place
of B. The following subroutine takes

    2^O(t s² + t s log(t+1)) poly(input size)

deterministic time. Here s >= 2, increasing a trivial bound if
necessary. Distinctness is separate from compatibility.

We use the row oracle of [slotpivot.md](slotpivot.md). Add t
independent universal-to-original dummy vertices U to H. If there
is no perfect matching, reject. Let M be the inverse of the
generic skew Tutte matrix of the padded graph over the rational
function field. On an even list beginning with U, the principal
Pfaffian of M is nonzero exactly for distinct subsequent names
whose deletion leaves H perfectly matchable. This follows from
Jacobi's identity and the matching criterion; repeated indices give
zero. Row independence on specified columns is tested by extending
an invertible minor one row and one column at a time. Jacobi
reduces these tests to arbitrary square Tutte minors, decidable
via [perfect path-matchings, Cunningham, Theorem 20 and discussion](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22).
We never evaluate a symbolic inverse numerically or replace a
signed determinant by its support.

When all slots are unpaired, ordinary matching with one list dummy
per slot solves the problem. Otherwise fix a focus slot a with
partner c. Fixing a value x permanently in a recursive call deletes
x from H, removes a, and restricts c to compatible names, removing
x from all remaining domains. Keep the original M at the parent.

### Failed extensions

Start the column set K with U. For each b other than a, consider
solutions W of the problem omitting a,b and their incident
constraints. Such a context assigns the outside slots, satisfies
their constraints and leaves H matchable after those deletions.
A pair of names x,y at a,b is covered by W if it satisfies all
constraints incident to a,b with W. Ignore collisions for this
definition. We construct contexts until all coverable pairs are
covered or a full solution is found.

Given the earlier contexts, group the names at a by their mask
of contexts compatible with their outside partner, and similarly
at b. With no outside partner the mask is full. For each two
realized masks with empty intersection do the following:

* If b differs from c, restrict c to values compatible with
  **some** name of the first mask class. If b has a partner,
  restrict it analogously with the second class. The two outside
  partners are distinct, so the choices of names in the two classes
  are independent.
* If b equals c, just check that some compatible pair occurs in
  these two classes. There is no restriction on outside slots.

Call the smaller solver on the remaining lists. A success supplies
a context covering a previously uncovered pair. Try all actual
extensions of this context by x,y, testing distinctness, constraints
and ordinary matching. Return a success immediately. Otherwise
record the context and restart the mask search. When no call
succeeds the coverage assertion follows directly from the two
tests. Add all recorded names to K.

There are fewer than R(s,s) recorded contexts for each b, with R
the two-color Ramsey number. Choose a newly covered pair for each.
For each earlier and later index color their link by a side where
the later pair fails against the earlier context. Such a side
exists because the pair is new. A homogeneous s-set gives (1)
in reverse order on that side, a contradiction. For b=c there
is at most one context.

### Linearization and representatives

Partition the domain of a by compatibility with all observed
outside values of c across all batches. Fix a cell and fix values
at all other slots satisfying their mutual constraints. On names x
in this cell compatible with the fixed partner, the full principal
Pfaffian is a linear functional of M[x,K].

Indeed expand along a. Dummy columns are in K. For the term at b
write y for its fixed name. If its coefficient is nonzero, the
outside tuple itself is a context by the principal Pfaffian test.
Thus a recorded context covers x,y. The same one works throughout
the compatible part of this cell because y is fixed and the mask
at a is constant. Write T for U followed by that context. Since
M[T,T] is invertible and the extension failed,

    M[x,y] = M[x,T] M[T,T]^{-1} M[T,y].

This is the vanishing of a two-index skew Schur complement.
It also holds on collisions by repeated rows and columns.
Consequently every term is linear in the indicated row entries.
The functional need never be computed.

Within each cell build a set S. While some partner value z has a
compatible row outside the span of the selected rows compatible
with z, add such a row, recording z. These are polynomial row
basis tests. Let l=|K|. Fewer than R(s,l+1) rows are added.
Color each earlier/later pair by whether the earlier row is
compatible with the later triggering z. A homogeneous incompatible
s-set gives (1). A homogeneous compatible (l+1)-set gives that
many independent rows by the greedy rule, also impossible.

For a solution in this cell the nonzero linear functional therefore
stays nonzero on some selected row compatible with its partner.
Nonvanishing already enforces distinctness. Branch by fixing a
to each selected name. This proves completeness by induction.

For the time bound, on m test names every realized mask is
determined by at most s-1 of its zero positions. Keep picking a
zero where some row agreeing on all previously picked zeros has
a one. Those witnessing rows in reverse order would give (1)
after s choices. At termination the mask is the union of the
one positions of all rows agreeing on the picked zeros. Thus at
most sum_{j<s} binom(m,j) masks occur. Using R(s,s) <= 4^s,
there are at most t 4^s tests at a, and l <= t+t² 4^s.
The usual binomial Ramsey bound on R(s,l+1) gives at most
2^O(s²+s log(t+1)) work factors and smaller calls per node,
apart from polynomial work per call. The depth is at most t.

## 2. Blocks in the current matching

Start with any perfect matching P ignoring color, rejecting if none
exists. Orient its blue pairs arbitrarily as left and right ends.
In the switch graph the pairs are vertices, adjacent if **both**
crossed left-right edges are blue. Put h=2^s. Every such graph,
including those obtained with other matchings and orientations,
has independence number at most h. On an independent set orient
i toward j when the cross from left i to right j is missing,
breaking ties. A tournament on 2^s vertices has a transitive
s-set by recursively retaining the larger in- or out-neighborhood.
This would give (1).

Keep a set Z of exceptional original pairs, initially empty. Let
z=|Z| and set

    g = z + 2h² + h,         K = 2g².

In the switch graph minus Z, if a component can be disconnected
into at least two nonempty pieces by deleting at most K vertices,
add such a separator to Z. Recompute g,K and repeat. Ordinary
vertex cuts suffice, ignoring cliques. Each step increases the
number of components, at most h by independence. Thus z and K
are bounded by functions of s alone even though the threshold
grows. Call the final components blocks.

In any block of m pairs, delete q <= K left and q right endpoints
arbitrarily. The survivors admit a blue matching across the sides.
For a nonempty surviving left index set A, its closed neighborhood
in the original block has size at least min(m,|A|+K): otherwise
its external boundary would disconnect A from a nonempty remainder.
Each of these indices provides a blue right neighbor by the
original pairs or a mutual switch. After q losses at least |A|
remain, so Hall applies. Empty blocks and singletons cause no
exception.

## 3. A local move toward any attainable target

Suppose Q is a target matching. Superpose P and Q with doubled
common edges. Repeatedly split alternating cycles as follows.

* Traverse a cycle and orient its Q blue edges along the traversal.
  More than h such edges give two with a mutual switch. Replace
  them in Q by the crossed edges. This closes the two remaining
  paths separately.
* On the P side group blue edges by original block and by whether
  traversal follows or opposes their stored left-right orientation.
  Use the same split if any group has more than h members. Never
  switch exceptional P pairs. Each new P edge still joins a left
  and right endpoint of its block and inherits this orientation.

The switch bound applies anew to the current pairs. Each split
increases the cycle count. Red edges never change, and the two
blue totals are preserved. Every final cycle contains at most g
blue occurrences in total: at most h on Q, at most 2h per block
on P, and at most z exceptional P edges. This does not bound
cycle length.

Give each cycle weight equal to Q blue count minus P blue count
on it. If the current count differs from k, add artificial unit
terms of the opposite sign to the total difference until the
sum is zero. Take a minimal zero-sum subcollection containing
a unit token, for example the part containing it in a partition
into minimal zero sums. It has at most 2g terms. Start with
that token, negating everything if needed to make it positive,
then take a term opposing the running sum. Proper prefix sums
including zero are distinct in [1-g,g] by minimality.

Use Q on just the chosen cycles and the rematched P elsewhere.
All tokens have the same sign, so this strictly reduces the
distance to k without crossing it. At most K blue edges on
either side occur on the chosen cycles. Consequently the new
matching consists of arbitrary red edges, a subset of the
original exceptional pairs, the balanced remainder of each P
block with at most K losses per side in total, and at most K
new blue pairs. The remainder need not keep the original pairing.

## 4. Searching without knowing Q

Try counts strictly between the current count and k, including k.
Enumerate retained exceptional pairs and losses per block, with
total losses including removed exceptional pairs at most K.
The proposed count fixes the number of new blue pairs; require
it between zero and K.

Remove retained exceptional endpoints. Use all remaining red
edges, adding m-q mandatory dummy vertices for each side of each
block, adjacent just to that side's original endpoints. Use two
deletion slots per new blue pair, with domains the remaining
originals and compatibility B. Apply Section 1. The residual
perfect matching chooses endpoints for every dummy. Replace the
dummy assignments within each block by the Hall repair of
Section 2, and insert the new and retained pairs. This gives
exactly the proposed count. Conversely the move proved in
Section 3 fits one guess and supplies the required deletions.

If no guess works, k is impossible. Otherwise restart from the
new matching, at most n times. All enumerations other than
polynomial scans depend only on s. This proves the theorem.

## Scope and checks

[Switchslot.py](switchslot.py) imports the finite mixed-minor
oracle from [slotpivot.py](slotpivot.py). It compares full target
decisions and witnesses with direct matching enumeration, tests
paired slots separately, and exercises a separator and a repair
with different left and right losses. The test oracle enumerates
path-matchings, so the code does not implement the polynomial
oracle of the theorem. These are finite checks of a hand proof.

The parameter can grow linearly even if blue itself is a matching:
its edges directly give (1). This case already encodes general
Exact Matching. Replace each original blue edge uv by a private
path u-a-b-v with red outer edges and blue middle edge. Unused
original edges force their middle edge; used ones force the two
outer edges. With m original blue edges the new target is m-k.
Thus the result does not settle unrestricted Exact Matching.

