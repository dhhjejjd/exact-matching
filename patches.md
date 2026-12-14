# Exact matching with a dense cover of one color

Let a loopless graph have arbitrary red edges. Supply p patches
covering its blue edges. A patch is a bipartite relation E on
two sets L,R of original vertices, using only blue edges, oriented
from L to R. Every blue edge needs at least one representation.
Patches may overlap, and even L and R can overlap as sets of names.
A vertex can be used only once in a solution.

Suppose each relation has no empty d by d rectangle. That is, any
d distinct left names and any d distinct right names have at least
one related pair between them. Here d >= 1.

**Theorem.** Exact Matching and witness recovery take deterministic
time n^O(pd+1) on n vertices with this supplied cover. The other
color is unrestricted. In particular the algorithm is polynomial
for fixed p,d. The cover condition can be checked by enumerating
left d-sets and counting common nonneighbors on the right.

For context [On the Exact Matching Problem in Dense Graphs](https://arxiv.org/abs/2401.03924)
gives algorithms under density and chord conditions on the input
graph. Here the density requirement applies separately inside
supplied pieces of one color. For instance with two disjoint blue
complete bipartite pieces, arbitrary red edges can occur within
or between pieces, or on additional vertices. There need be no
global density guarantee. The proof below uses Hall's theorem
and ordinary perfect matching.

## A small set controlling all possible Hall failures

Work in a single patch. A selection consists of disjoint sets
X in L and Y in R of common size t. Write N_B(S) for the neighbors
of S in a right set B. For d >= 2 put a = 3d-4. Fix a set B of
a right anchors. Construct J on the left starting empty. While
there exists a nonempty T outside J of size less than d with

    |N_B(T) minus N_B(J)| < |T|,

add all of T to J. Search for T by enumeration.

**Claim.** The final J has fewer than d vertices. Moreover for
any Y containing B, every inclusion-minimal Hall-deficient left
set S against Y of size less than d is contained in J.

For the first part, each step adds at most |T|-1 new neighbors. At the first step reaching
d vertices, there have been at least two steps and the total
size is at most 2d-2. The neighborhood therefore has size at most
2d-4, leaving at least d anchors untouched. This is impossible.

For the second part suppose T = S minus J is nonempty. Minimality
gives at least |S intersect J| neighbors in Y for S intersect J.
All of S has at most |S|-1 neighbors there. Thus

    |N_B(T) minus N_B(J)|
       <= |N_Y(S) minus N_Y(S intersect J)| <= |T|-1.

This contradicts termination. The argument confines the entire
minimal obstruction against the final selection, even when adding
neighbors has repaired smaller obstructions against B alone.

## A union of simple selection rules

For each patch and size t generate rules of the form

    required left subset X subset allowed left,
    required right subset Y subset allowed right.

The common size and disjointness are implicit. A rule accepts
only selections admitting a perfect matching of the patch, and
the union accepts every such selection.

For d=1 the relation is complete so use unrestricted sets. For
t <= a enumerate X,Y outright and keep the successful pairs by
ordinary matching. Otherwise guess disjoint size-a anchors A,B
on left and right admitting a matching between them. Construct
J as above and K symmetrically using A. Guess up to 2(d-1)
additional disjoint blue patch edges outside the anchors, each
meeting J on the left or K on the right. Require A,B and the
respective ends of these edges. Forbid all other members of J
on the left and K on the right. Allow all remaining names on
their respective sides.

Completeness follows by taking any a pairs of a witnessing
matching for the anchors and all remaining pairs meeting the
exceptional sets in the indicated roles. For soundness, all
required endpoints are paired within the selection by the anchor
matching and extra edges. Any minimal deficient left set of size
less than d is contained in J by the claim. Its selected vertices
are required and already have distinct partners, a contradiction.
The same holds on the right. If a deficient left set has at least
d vertices, the right vertices it misses are fewer than d by
the rectangle condition. They form a deficient right set since
their neighbors are confined to the complement of the left set,
which is strictly smaller. This too is impossible. Hall now gives
a matching. The final matching may rearrange the initially guessed
pairs.

## Ordinary matching combines the patches

For target k red edges guess all t_i summing to n/2-k, rejecting
invalid sizes and odd n. Choose one rule per patch. Give each
patch side t_i distinct dummy vertices joined to all its allowed
original vertices. Retain the original red edges only. If two
different sides require the same original vertex, discard the
guess. Restrict each required vertex to its own side's dummy
edges, removing its red options as well.

An ordinary perfect matching now assigns disjoint selections of
the correct sizes to the patches. Replace each set of dummy
assignments with an actual blue matching by the rule just proved.
Exactly k red edges remain. Conversely assign each blue edge of
a desired solution to one patch representing it, choosing an
orientation there. The completeness of the rules and arbitrary
bijections to the dummy slots give a successful guess.

There are at most n^O(d) rules per patch and size, including
anchor choices and extra edge guesses. The tests and generation
also take n^O(d) time per patch and size. The auxiliary graph
has at most 2n vertices. This proves the bound. The method keeps
existence and witnesses only. Different rules can accept the same
selection, so their counts cannot simply be summed.

## A limitation of this representation

For a relation of q disjoint identity edges on two disjoint sides,
at size floor(q/2) only identical index sets on the two sides work.
Any product rule accepting two different such pairs would accept
a crossed pair that fails. Thus even arbitrary products of left
and right families need at least binom(q,floor(q/2)) rules.
Identity edges alone are easy to match. The lower bound concerns
this representation, not Exact Matching decision in general.

Run [patches.py](patches.py) with Python 3.10+ and NetworkX 3.x.
The program checks the rules against 884 balanced selections,
including Hall failures, and compares all five targets on 40
small graphs with overlapping patches against enumeration. It
also tests overlapping sides and d=1. These are finite checks of
a hand proof. The algorithm needs a suitable supplied cover and
does not give a polynomial bound on unrestricted inputs.

