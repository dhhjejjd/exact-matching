# A ternary support with one exceptional frequency

This note considers a restricted family of the [Walsh sign filters](signblock.md).
In the two-bit digit alphabet $\{0,1,2,3\}$, allow any real weights on

$$
D_h\cup\{0^h\},\qquad D_h=\{1,2,3\}^h.
$$

**Claim.** For $h=1,2,3,4$ the minimum supports in this family are
$3,9,26,79$ respectively. For $h\ge5$ every such support has size
at least $228\cdot3^{h-5}+1$. Thus no single block in this family
improves the per-pair base $26^{1/3}$. In particular the unrestricted
four-pair tensor construction with 78 terms already leaves this family.

## From signs to boxes

Let $H=J_4-2I_4$, with $J$ all ones. Write $p_w=f(w)c_w$ as in
the main note. On one digit $f(x)f(w)(-1)^{x\cdot w}$ is $-1$ exactly
when $w$ equals the bit swap of $x$ followed by complementing both bits.
Thus strict sign representation is equivalent to

$$
H^{\otimes h}c>0.
$$

This also exhibits the symmetry under arbitrary independent relabeling
of the four symbols at each coordinate, applied to rows and columns.
Let $y$ be the output restricted to $D_h$, and $d=c_{0^h}$.
Since $(J_3-2I_3)^{-1}=(J_3-I_3)/2$ has row sums one,

$$
c_s=2^{-h}\sum_{t\in E_s}y_t-d,\qquad
E_s=\{t\in D_h:t_i\ne s_i\text{ for all }i\}.
$$

If $d\le0$, all ternary entries are nonzero. Otherwise scale to $d=1$.
At an output word with just one zero, the entry is the sum of $y$ on
the corresponding ternary coordinate line minus 4. Indeed the three
ternary rows sum to one on each ternary column in that coordinate,
and the exceptional column contributes 3 instead of $-1$.
Every such line therefore has mass strictly above 4.

Let $Z$ consist of ternary words with $c_s=0$. Each $s\in Z$ gives
a box $E_s$ of mass exactly $2^h$. A multiset of lines fitting inside
these boxes with multiplicity gives an obstruction if its total mass
must exceed the box budget.

## Two forbidden configurations

* Distinct words in $Z$ have Hamming distance at least three.
  If they differ in one coordinate, fixing the common coordinates to
  any allowed values leaves two pairs of symbols covering a full line.
  Summing over the $2^{h-1}$ choices costs more than $2^{h+1}$.
  If they differ in two coordinates, each of the $2^{h-2}$ slices
  contains two $2\times2$ squares meeting in one cell. Together they
  cover the row and column through that cell with the cell counted
  twice. Again the mass exceeds $2^{h+1}$.
* The graph joining words of $Z$ at distance three is triangle-free.
  For three words at pairwise distance three, the sum of distances is
  odd. Some coordinate must have three distinct symbols, since every
  coordinate with at most two symbols contributes zero or two.
  Slice there at each of the three symbols. Exactly two boxes occur
  per slice and their projected centers have distance two. The preceding
  two-square argument costs strictly more than $2^h$ per slice,
  contradicting total mass $3\cdot 2^h$.

These arguments use only positive line masses and work for either
sign of each nonzero ternary coefficient. In lengths one and two
there is at most one omission, and in length three at most two.

## Four coordinates

Four words would have at least four pairwise agreements in total,
one per coordinate. An agreement on a coordinate gives a distance-three
edge, and each edge gives just one agreement. A triangle-free graph
on four vertices has at most four edges, with equality only for a
four-cycle. Thus each coordinate has a single repeated pair, and the
pairs run around the cycle. Reordering coordinates and naming the
three ternary symbols **0,1,2 locally in this paragraph**, we get

~~~text
0110  0021  1002  2200
~~~

The four boxes together cover the following 16 lines with multiplicity,
where a star is the free coordinate.

~~~text
*021 *022 *110 *111 *112 *121 *210 *221
0*11 2*02 10*1 10*2 11*2 12*2 21*0 012*
~~~

[signblock.py](signblock.py) checks all 81 pointwise inequalities.
The lines cost more than 64 and the boxes have mass exactly 64.
Therefore at most three words are omitted.

For attainment use $c_{0000}=6$ in the original alphabet and ternary
weights 5, 7, 6 on multiplicity patterns $(3,1),(2,2),(2,1,1)$
respectively. All other weights vanish. Direct evaluation gives
minimum margin 4 and support 79. For three pairs use the main note's
26-term filter. For one or two pairs take all ternary weights one
and the exceptional weight zero. The one-coordinate row sums on
ternary columns are 3 or 1.

## Longer blocks

Take any 16 omitted words in length five. At each coordinate the most
balanced split is $6,5,5$, giving at least 35 agreeing pairs. Over
five coordinates there are at least 175 agreements. Since a pair has
at most one agreement unless its distance is three, this forces at
least $175-\binom{16}{2}=55$ distance-three edges.

Fix a vertex and rename its symbols to zero. Its neighbors have
weight three and mutual distances at least four by the two forbidden
configurations. At a given coordinate with a given nonzero symbol
there are at most two neighbors. They must differ in all four
remaining coordinates, so their sets of two remaining zero positions
are disjoint. This gives at most $5\cdot2\cdot2=20$ incidences,
and degree at most six. There are at most 48 edges, a contradiction.

Hence at most 15 omissions occur in length five. For larger lengths,
fix the suffix beyond the first five coordinates. Both forbidden
configurations remain forbidden inside this slice. The resulting
support size is at least $3^h-15\cdot3^{h-5}+1$ for positive $d$.
For $d\le0$ the full ternary cube already suffices for the lower bound.
Finally $229^3>26^5$, $685>26^2$ and each next lower bound from
length six grows by a factor at least $3-2/685>26^{1/3}$.

This argument only controls the stated support family and its
symmetry images. It gives no general exponential lower bound of
that base for the unrestricted problem.
