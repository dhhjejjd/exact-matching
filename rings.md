# Three-connected contractions and opposite-parity pins

In the symmetric red-identity assignment model of [turns.md](turns.md),
suppose every single flip at a minimum A has gain at most two.
Contract its swaps in the label graph H to obtain K with the edge
signs of [minor.md](minor.md). Call a cycle odd if its sign sum is
one modulo two. The gain g of any simple cycle is a sum of local
unordered transition costs (one for a same-port turn, minus one for
a singleton, zero otherwise). It belongs to [0,2] and has the cycle's
parity. Thus **every odd cycle has gain one**.

**Theorem.** If the underlying simple graph of K is 3-vertex-connected,
a constant number of pins forces an optimal matching of parity opposite
to the all-red maximum, whenever this parity occurs. No degree lower
bound beyond connectivity, density assumption, or fixed-label bound
is needed. The constant from the proof is not effective for practice.

The main step is that three vertex-disjoint odd cycles of at least
three vertices each cannot be pairwise joined by three vertex-disjoint
paths per pair. The three linkage systems need not be mutually disjoint.
This step uses the finite rational calculation in [rings.py](rings.py).

## 1. Effective lengths

On any subgraph of degree at most three we can assign incidence
weights so the cost of each transition is the sum of its two incidence
weights. At degree two split arbitrarily. At degree three use
(t12+t13-t23)/2 at incidence 1 and permute indices, where tij is the
transition cost. A path length sums both incidences of every path
edge, including the endpoint incidences. Thus a cycle length equals
its gain. Lengths need not be nonnegative.

For two disjoint odd rings joined by two disjoint links, with interiors
off the rings, their link lengths sum to zero. Indeed choose one of
the two arcs on each ring to make a mixed cycle using both links.
Switching either arc toggles parity. Thus two complementary choices
are odd. Their gains sum to two, counting each ring once and both
links twice. The rings alone contribute two. Consequently with three
disjoint links each has length zero, by applying the pair identity
three times in the same representation.

## 2. Two triples at a middle ring

Suppose disjoint odd rings A1, B1, C have three disjoint links from
A1 to C and three from B1 to C. All interiors avoid the three rings.
The families are disjoint except for possibly shared terminals on C.
Call the terminal types X, Y and S (first only, second only, shared).

Apply Section 1 to each triple separately. All six links have zero
length in their respective systems. At a shared terminal the two
systems may split the two incidences of C differently. We now keep
track of that freedom explicitly.

Index the n distinct contacts around C clockwise from zero. Use the
first split at shared contacts and the sole available split elsewhere.
Write a_i for the length of the clockwise gap from i to i+1.
Their sum is one. At a shared contact i, switching to the second
split adds b_i to the outgoing ring incidence and subtracts b_i
from the incoming one, since their sum stays fixed.

Build possible A1-to-B1 links as follows.

* Take a clockwise proper arc i to j between distinct contacts, using
  one X link and one Y link in either order. S may supply either.
  Its effective length is the sum of the traversed gaps, plus b_i
  if starting with Y at S, minus b_j if ending with Y at S.
* At a shared contact use both links directly, assigning the resulting
  length an independent variable c_i. This permits any transition
  between the two link edges at that contact.

Every pair using disjoint sets of contacts (including all contacts
passed internally) has lengths summing to zero by Section 1. To see
that the formulas still apply, keep the same incidence weights at
A1 and B1. At each used end of a clockwise arc take the split for
the link used there. At internal contacts only the sum of the two
ring incidences matters. For a direct passage the two outside link
pieces and their common transition have a fixed total independent
of the other passage. No degree-four incidence decomposition is
being assumed.

These homogeneous equations imply sum a_i = 0. Here is the entire
finite check, with redundant cyclic orders retained.

| Contact multiset | Orders | Ranks of pair equations | Rank increase on adding sum a_i = 0 |
|---|---:|---|---:|
| XXXYYY | 20 | 5, 6 | 0 |
| SXXYY | 30 | 6, 7 | 0 |
| SSXY | 12 | 7, 8 | 0 |
| SSS | 1 | 9 | 0 |

For each permutation, [rings.py](rings.py) creates one coefficient
vector per allowed link in coordinates (a,b,c), adds vectors in
each disjoint pair and performs exact elimination over the rationals.
The last row tested is the indicator of all a coordinates. The zero
rank increase proves the assertion, contradicting gain one on C.

## 3. Obtaining the forbidden system

Three disjoint odd rings joined in a triangle by disjoint paths at
distinct terminals are already impossible by [necklace.md](necklace.md):
choosing the two routes independently on each ring gives a gain
range of width at least three.

Let A1, B1, C be three disjoint odd rings with three disjoint paths
available between each pair, as guaranteed by Menger in the stated
connectivity regime for rings of size at least three. Trim three
A1-to-B1 paths to avoid both end rings internally. Call a path direct
if it avoids C.

* If none is direct, truncate from both ends at first contact with C.
  This gives Section 2, including possible shared contacts.
* If exactly one is direct, use it and the A1 half of one remaining
  path and B1 half of the other. This gives the forbidden triangle.
* With two direct paths, distinct first and last contacts of the third
  also give a triangle. If its only contact is x, work in K-x.
  Join C-x to the union of the end rings, direct paths and surviving
  halves, with interior off both sets. Such a connector exists by
  connectivity after deleting x. From its landing point follow a
  half or a direct path to an end ring, or stop if already there.
  Use the other end ring's original half up to x. At least one direct
  path is still free, including its terminals. This gives a triangle.
* With three direct paths, link C to their union with the two end
  rings by three disjoint paths, truncating at first hit. They exist
  by the assumed C-to-A1 linkage. If all land on one end ring, use
  it as the middle ring of Section 2. Otherwise two paths can be
  continued to different end rings. For contacts inside one direct
  path use their order toward its two ends. For contacts on distinct
  paths choose opposite directions. A contact already on an end
  ring stays there. These two continuations together occupy at most
  two of the direct paths or their terminals. The third gives a
  triangle.

Only connectivity of K-x in the shared-contact case needs care if
one assumes just pairwise linkages instead of 3-connectivity. A
C-to-A1 linkage itself supplies a path avoiding x, which suffices.

## 4. Returning to forcing

An odd digon lifts to an odd cycle in H of length at most four by
inserting swap edges at different ports. In that case a shortest
odd lap has length at most four and pinning its steps suffices:
all other labels can stay fixed.

Otherwise the subdivision G of [minor.md](minor.md) has at most two
disjoint odd cycles, since these project to disjoint odd rings in K.
By [petersen.md](petersen.md) it contains no Escher wall of height 50.
Apply [Reed's theorem as stated in Theorem 18](https://arxiv.org/pdf/1605.07082#page=14)
at k=50 to G. Thus at most f(50) vertex deletions make G bipartite.
As in the final section of that note, projecting these deletions and
removing the corresponding labels makes H bipartite after at most
2f(50) deletions. Pinning both assignment incidences of each removed
label in a best opposite-parity permutation suffices. This gives the
absolute bound max(4,4f(50)).

The proof uses human arguments, rational computation and the cited
theorem. There is no Lean formalization. The underlying symmetric
optimization already has a shortest-odd-cycle solution. The result
concerns certificates, and does not settle low-connectivity
contractions or general Exact Matching.
