# Compressing blue links to a matching problem on paired roots

Consider disjoint alternating cycles of length 2q with additional
blue links forming a matching on their vertices. Number the vertices
locally from 0. The edges starting at even positions in the forward
direction are blue and those starting at odd positions are red.
We allow links within a cycle. The [uniform reduction](uniform.md)
shows why the following special case matters: even if each cycle
has only one even vertex incident to a link, midpoint decision
already represents general Exact Matching.

Call the link endpoints ports. Put

* r = number of links joining two even ports,
* b = number of distinct links incident at an even port of a cycle
  having at least two even ports.

**Theorem.** The entire red-count polynomial can be computed in
deterministic time O*(2^(r+b)) and polynomial space, suppressing
polynomial factors in the graph size. In particular this is polynomial
for r+b logarithmic. When b=0, the only remaining matching sum is
on 2r vertices, irrespective of how many links join two odd ports.
The entries are polynomials with nonnegative coefficients.

## One even port at most

Rotate each cycle by an even shift so its even port, if present,
is 0. A cycle is idle, contributing D = 1+x^q, or uses the even
port and exactly one odd port. Indeed the internally matched vertices
come in opposite-parity pairs. Using odd port 2t+1 forces a unique
internal completion contributing x^t.

Make a directed graph on the cycles. A link from an even to an odd
port points from the former cycle to the latter. Outdegree is at
most one. The endpoints of the r even-even links form r pairs of
roots, each with no outgoing arc. Other terminal vertices have no
even port. Each vertex therefore leads to a root, a dead end, or a
directed cycle.

In a matching, an active vertex must use its outgoing arc if present,
and can receive only one used link at an odd port. Thus:

* A basin ending at a dead end is idle.
* In a basin with a directed cycle, only that cycle can activate.
  It is all on or all off. An entering path would require two odd
  uses at its first point on the cycle. This includes self-loops.
* Elsewhere, each used odd-odd link starts two paths. Follow the
  forced arcs until reaching roots. The two paths must end at
  distinct roots and no two paths can merge. Conversely a used
  even-even link activates both roots. Tracing each root backwards
  must eventually reach an odd-odd link, since its basin is a tree.

Write T_i for all vertices leading to root i, including i itself.
For a set S let I(S) be the product of idle polynomials on S.
An active path P includes both endpoints, and its weight a(P) is
the product of the forced monomials, using the odd port at its
start and the arriving arc at every subsequent vertex.

Construct a symmetric matrix W with zero diagonal on the roots:

1. For each even-even pair i,j add I(T_i union T_j) to W_ij as
   the idle option. Write both symmetric entries throughout.
2. For each odd-odd link giving paths P,Q to distinct roots i,j,
   add a(P)a(Q) I(T_i minus P) I(T_j minus Q) to W_ij. Keep this
   option even when i,j are themselves a default pair.

A perfect matching of roots chooses either the idle option for a
pair or real paths for both its members, possibly to different
partners. These choices always lift because different root trees
are disjoint. In the latter case insert the original even-even link.
All unused vertices in these trees must be idle. Therefore the
desired polynomial is the hafnian of W (the unsigned sum of products
over root pairings) times the factors outside the trees. Dead basins
contribute their idle product. A basin U with directed cycle C
contributes

    I(U) + I(U minus C) times the product of active monomials on C.

The same proof permits any prescribed vertices to be forced active:
replace their idle factors by zero, without dividing by an idle factor.

## Several even ports

Enumerate the statuses of the b specified links. In each cycle with
multiple even ports, cut at the even vertices using a selected link.
If there are none, this cycle must be idle and no incident link can
be used. Otherwise, between each selected even vertex and the next
one in cyclic order, exactly one odd port must be used. Indeed the
intervening path has odd size and removing two odd ports would leave
an odd gap. Removing just one gives a unique internal completion.

Treat each segment, starting at a cut and excluding the next cut,
as a separate forced-active vertex. Its initial even port is the
only available even port. The odd port at offset 2t+1 contributes
x^t as before. All other even links at this cycle have been deleted.
This transformation is reversible even for a link between two
segments of the same cycle. A selected link lost at a necessarily
idle neighbor makes the branch infeasible, since its forced segment
then has no usable even port. The number of even-even links never
increases. Summing the disjoint branches gives the bound.

## Exact arithmetic

We use the [Björklund–Gupt–Quesada hafnian formula](https://arxiv.org/abs/1805.12498).
For s remaining root pairs let J exchange mates. For every subset S
of pairs restrict W and J to their endpoints, forming M = W_S J_S.
Take the coefficient of z^s in

    exp(sum over k=1,...,s of trace(M^k) z^k / (2k))

and sum with sign (-1)^(s-|S|). Inclusion-exclusion retains precisely
collections of closed alternating walks visiting all s pairs. With
only s steps they visit each once. A component of k pairs has 2k
rooted oriented descriptions, including the single-pair case. The
exponential removes component order. The result counts each matching
once, so cancellation in this auxiliary computation does not require
any sign assumption on the input matchings.

For exact integer evaluation, scale coefficient t by 2^t t! to
obtain d_t. Logarithmic differentiation gives d_0 = 1 and

    d_t = sum over k=1,...,t of
          2^(k-1) (t-1)!/(t-k)! trace(M^k) d_(t-k).

Divide the signed sum just once by 2^s s!. The implementation evaluates
x at 2^(|E|+1). Each final coefficient is at most 2^|E|, so base
expansion is exact. Intermediate integers have polynomial bit length:
entries encode products on at most N vertices and polynomially many
alternatives, and trace products involve only O(N) factors with at
most factorial-scale combinatorial multipliers. Subsets are processed
one at a time.

## What survives the compression

On the graphs of uniform.md, each chain starts with an even-even
link and ends at the other vertex cycle via an odd-even link.
The two root trees represent the original pair. The odd-odd links
are exactly the input edges. Hence r=m/2 for input order m, and
the real root options reproduce the input graph, in addition to
the idle alternatives. The reduction and compression together
explain why merely shortening those paths does not settle the
polynomial-time question.

[forest.py](forest.py) runs beside [uniform.py](uniform.py).
It compares complete count polynomials with independent vertex
deletion on 421 direct examples and 196 outputs of the uniform
reduction. It also compares 50 numerical hafnians against direct
pairing enumeration. These checks are finite, with no proof assistant
formalization.
