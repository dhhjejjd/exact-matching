# Half-size Exact Matching after bounded edge decisions

Take the marked cubic packing model of [livex.md](livex.md).
Each vertex points to a neighbor. A legal packing is a union of
vertex-disjoint cycles using the pointed edge at every visited
vertex. Size counts visited vertices. A pin requires or forbids
one edge. Consistency here means that **some** packing obeys the
pins, with no size condition.

**Theorem.** Given a simple red-blue graph of even order n >= 4,
a target 0 <= k <= n/2 and a nonnegative integer t, construct
a marked simple cubic graph of order N = O((t+1)² n²) with
the following properties.

* N is divisible by four. For each 0 <= j <= n/2 the perfect
  matchings with j red edges are in bijection with the legal
  packings of size N/2 + j - k.
* For any consistent p <= t pins, the remaining sizes include
  **t+2-p consecutive integers strictly below N/2 and as many
  strictly above N/2**.
* The cubic graph is 3-vertex-connected and has positive constant
  edge expansion for fixed t (the bound may depend on t). Every
  edge is on a legal single cycle.

Expanding each vertex to a red three-vertex path with its marked
port in the middle gives the same assertions about counts and pins
in Exact Matching. A blue edge is selected exactly when the
corresponding packing edge is absent. A red edge is selected
exactly when the packing uses its unmarked port. Connectivity
and expansion refer to the contracted graph.

Thus after p pins the extrema straddle the target, the gcd of
differences is one, and for every modulus up to t+2-p even
the extrema **in the target residue** straddle the target.
The same holds for a joint modulus within that bound. Taking
t=h+q-2 suffices for h pins and q consecutive values on each
side, q >= 2. This strengthens the no-instance example of
[slice.md](slice.md) by carrying a general input and preserving
its multiplicities in the encoded interval. It is a limitation
of specific pruning criteria, not of all uses of optimization
or a lower bound for deciding Exact Matching.

## 1. The core

Write r=n/2, and put

    b=2t+8,    P=8n²,    W=64bP,    delta=4P+1.

Use the construction and notation of [livex.md](livex.md)
with guard length g=r+240b, and increase its padding budget Q
by b delta. Thus the core has order

    2(D+k+b delta),

where D is the sum of the n baseline tree depths, recomputed with
this g. Open one link per opposite pair of padding chains by
removing the link between their first new vertices. This makes
n²/2 openings; keep the two ends of each for reconnection.
No tree edges or marks change.

Here are bounds used below. Write h=1+ceil(log2(n-1)), m for
input edge count and U for the total bottom order in livex.md.
Then h<=n, U<=4n²+m+1, and

    D = 12n² + U - 2m + 2ng + nh,       D+r <= 17bP.

The padding lengths are one plus the rounded shares of the
new Q among n²/2 pairs, hence between 2 and 200b. Indeed the
mean share is at most 11+2g/n+2h/n+1/n+2b delta/n².
Every auxiliary link within the core has an end of depth at
most its backbone length plus 200b. This also holds on the core
end of every new link at an opening. Consequently an auxiliary
choice loses more than r at that end relative to baseline.
At most r depth bonuses of one can arise, all on links with at
most one such bonus. Inactive trees also lose more than r.
The contribution of core vertices is at most D+r, and at least
D only if every tree is active and every selected link there
is real. Then the contribution is D+j for the unique input
matching encoded by those choices, of red count j. This uses
the root-to-link description in livex.md, which remains valid
for links leaving the core.

## 2. Switch modules

Use b modules, one hub and b-1 leaves. A module is two chains
of W vertices with roots pointing to each other and every other
vertex pointing toward its root. Join the terminals directly.
Index left vertices by i=0,...,W-1 in increasing depth, and
right vertices in decreasing depth, so their depths are i+1
and W-i respectively. Join left i to right pi(i) by a rung.
Each chain contributes either zero or one root-to-link path.
The two roots are active together.

Here is the permutation. Use 64b consecutive bands of P indices
on each side. A band has n² cells of eight positions, numbered
0 through 7. Use the same five grid permutations as in livex.md
at positions 0 through 4 within each band (position zero is
identity). On the remaining indices start with identity and
make these disjoint swaps of images, numbering bands and cells
from zero.

1. For each successive pair of bands swap position 5 in the
   earlier with 6 in the later, at every corresponding cell.
2. In cell zero swap position 7 between bands zero and four.
3. In band zero, cell one, swap positions 6 and 7.

The rung weight is W+1+i-pi(i). There is a unique maximum of
W+delta from step 2. Its mate under the swap has weight W+1-4P.
All remaining weights are between W-4P and W+2P. In particular
there are choices W+1 and W+2. A terminal-to-terminal choice
weighs 2W, separate from the rungs. The index-zero identity
rung runs from the left root to the right terminal, and the
last index is also fixed. No rung duplicates a chain, mutual
or terminal edge.

### Splicing

In the hub open the identity rungs in position 7 of the first
n²/2 cells in band 32b. Match them bijectively to the core
openings. For each pair of openings join one core end to the
left hub end and the other to the right hub end. Each such
hub end has depth within P of W/2.

For leaf l=1,...,b-1 open the position-7 identity rungs of
every cell of band 32b+l in both that leaf and the hub.
For each index connect the hub's left end to the leaf's right
end and vice versa. Each such link weighs W+1. None of these
splices touches the distinguished maximum, the consecutive
choices or the corner rungs. The resulting graph is simple cubic.

## 3. Why only the desired witnesses hit the interval

The half order is

    K = N/2 = bW + b delta + D + k.

It is even: D+k is even by the parity correction in livex.md,
and b is even. For any packing let u be the number of active
modules plus the number using their terminal-to-terminal link.
The contribution of all module vertices is between

    u(W-4P)  and  u(W+delta).

Indeed each ordinary rung or hub-leaf link uses two paths,
counting as one unit. Hub-core links occur in pairs by parity
of the number of active module chains, and their two hub depths
together are within 2P of W. Terminal links count as two units.
An equality at the upper bound with u positive requires only
distinguished maximum rungs. Any other unit loses at least 2P
(including the two units of a terminal link taken together).

If u<b, the upper bound plus D+r is below K-k. If u>b,
the lower bound alone exceeds K-k+r since
(b+1)(W-4P)>b(W+delta)+D+r. For u=b a loss of 2P cannot be
offset by r bonuses. Thus every module must take its unique
maximum rung. The core must contribute D+j, proving the
bijection in both directions.

## 4. Conditional counts

Start with any packing satisfying the pins. Keep its core and
hub choices. Freeze every leaf touched by a pin and every leaf
linked to the hub by the packing. An edge touches at most one
leaf and the hub selects at most two external links. Thus at
most p+3 modules including the hub are frozen. The other leaves
have no selected links to the hub and can be set independently.

Put z=t+1-p. Choose z free leaves and in each use either W+1
or W+2, producing z+1 consecutive totals. Set all other free
leaves inactive. Even the largest total is at most

    2(p+3)W + D+r + z(W+2) < K.

Instead set those other leaves to their terminal links. Even
the smallest total is at least

    2(b-p-3-z)W + z(W+1) > K.

Both inequalities follow from W=64bP and D+r<=17bP.
All pins are preserved. This is an existence argument and does
not require knowing a matching at the desired count.

## 5. Structure

**Support.** Surviving core links can be completed as in livex.md
using the complete top links. Every core tree edge is above a
terminal, and none of the opened links was at a terminal. Inside
a module a single rung closes a legal cycle with the mutual edge;
the terminal link covers the full chains. Both new links of any
one splice give one legal cycle together with the paths and
mutual edges of the two participating pairs. For a core opening
its two chains belong to opposite root trees, as required.
Thus all edges are usable. Even activating all remaining pairs
is possible by taking independent top or terminal choices.

**Connectivity.** Before splicing, the restored core is
3-vertex-connected by the top-link and terminal argument in
livex.md. Each restored module has a Hamiltonian cycle given
by its chains and the root and terminal junctions. A cut of
size at most two would split that cycle into two arcs closed
under all rungs. Both arcs would meet both chains, so each
contains exactly one junction. The arc containing the roots
would contain proper prefixes of both chains, contradicted by
the index-zero rung.

After opening, every individual part remains connected and
bridgeless: the modules retain their Hamiltonian cycles and
the core retains all top links and internal cycle witnesses
described above. A cut of size at most two can therefore split
at most one part. If it splits none, each adjacent pair of
parts has at least n² cross edges. If it splits one, every
removed edge of that part crossing the induced cut in its
restoration costs at least one distinct crossing splice edge,
since its two new neighbors are in the same intact part.
This contradicts 3-edge-connectivity before opening. As in
[ringshift.md](ringshift.md), for simple cubic graphs this
implies 3-vertex-connectivity.

**Expansion.** Fix t. The core's grid cells have bounded size
depending only on t and retain all internal attachment paths
and grid links used in the expansion proof of livex.md. Removing
the first padding links does not affect that proof. Each module
band on both chains consists of connected cells of size 16 via
the identity rungs at position zero. The four other grid maps
give the [Margulis–Gabber–Galil expander](https://webusers.imj-prg.fr/~julien.marche/Ref_GL_GT/LinialHooryWigderson_expander_survey.pdf#page=65)
after cell contraction. Thus each band expands uniformly by
the same split-cell argument as for the core.

For clarity, treat the core and all bands as separate pieces.
There are boundedly many for fixed t, each of order O_t(n²).
Successive bands in a module share at least n² links by step 1,
and the splices also give at least n² links per adjacency in
a connected graph of pieces. In a cut of size f, the sum of
minority sizes within pieces is O_t(f) by internal expansion.
If all majorities agree, this bounds the smaller side. Otherwise
adjacent pieces with opposite majorities have at least n² links
between them, all crossing or incident to a minority vertex.
Cubic degree gives n² <= f + O_t(f), again sufficient.

## Verification and limits

[pinhalf.py](pinhalf.py) uses [livex.py](livex.py) for a matching
count routine. It represents the large graphs by streaming edges.
The tests check permutations, weight bounds, shifted core counts
and the conditional inequalities, and scan all degrees and marks
on one instance. The core count check uses maximum endpoint depths
to discard choices provably below the encoded range. The tests
do not enumerate all pin patterns or formally verify the proof.

The construction is polynomial in n and t, not in the bit
length of an arbitrarily large binary t. No uniform expansion
constant is claimed when t grows. More informative arithmetic
tests or conditioning on whole modules may still succeed.

