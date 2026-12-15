# A width lower bound for universal edge groupings

The coefficient algorithm in [cuteval.md](cuteval.md) allows a single
variable to stand for many graph edges. Can one prepare a small
library of such substitutions so that one always preserves the target
and has small subspace width? Here is a limitation even at the middle
red count.

## Model and result

On the complete bipartite graph with 2m vertices on each side, m
even, a test fixes a variable label g(i,j) and a nonzero rational
scalar a_ij per edge. At most q distinct scalars occur in one test.
The test also fixes a binary decomposition tree on the labels. Given
a coloring c, form

    M_ij = a_ij x_{g(i,j)} y^{c(i,j)}.

Success requires that [y^m] det M be nonzero as a polynomial in x.
We also require small width over Q(y) on the specified tree. This
is the width of the alternating lift of M: a label set contributes
the sum of the column spaces and, in separate coordinates, the sum
of the row spaces of its coefficient matrices. Width measures the
intersection dimension across a cut. The determinant agrees up to
an overall sign with the Pfaffian of the lift.

**Theorem.** For fixed q there are positive constants c_q,d_q such
that any library covering all feasible colorings with successful
tests of width at most c_q m has at least exp(d_q m) members for
all sufficiently large even m. If each test has o(m) labels
uniformly, its tree may even be chosen after seeing the coloring.

The proof allows different palettes per test. It does not cover
arbitrary rational edge weights with no palette bound, general
linear forms per cell, or substitutions designed from the coloring.
It is a lower bound on a restricted compression strategy, not on
Exact Matching. Even the hard distribution below has easy witnesses.

## A distribution with a forced count

Every edge of the last m rows is red. Choose independent uniform
permutations of the first m rows and first m columns. Pair consecutive
positions on each side, forming m/2 disjoint two-by-two blocks by
corresponding pairs. Their edges are blue. All other edges are red.
Every input admits a perfect matching with exactly m red edges.

Remove a factor y from every last row. This preserves all cut
dimensions over Q(y) by a common invertible row transformation.
The target is now the constant determinant coefficient. At zero
the matrix has block form

    [ B   0 ]
    [ C   D ]

with B block diagonal up to the chosen permutations. Success implies
that D and every two-by-two block have nonzero determinants over Q(x),
even when variable labels recur in different blocks.

## What a split rectangle costs

Call a rectangle bad if the two diagonal products of its **scalars**
are equal. Fix a cut of the labels. If a bad block uses labels on
both sides and its polynomial determinant survives, its two cut
sides together contribute at least five dimensions in the alternating
lift, compared with four for an unsplit full block.

Indeed a singleton versus three edges contributes at least 2+4:
a generic combination of the three edges is invertible by its unique
matching. Opposite edge pairs contribute 4+4. In a split into two
stars each side contributes two if the star uses one label, three
if it uses two. If both stars use just one label, both determinant
terms use the same monomial and cancel by badness. These exhaust
the splits.

The bounds add. For each side the images of block diagonal coefficient
matrices in B sum directly over blocks, since the input coordinates
of different blocks can be chosen independently. This holds for
transposes as well. In the whole triangular matrix project column
images onto the first m coordinates. The kernel includes the trailing
column images from D. For row spaces project onto the last m
coordinates and use B in the kernel. Summing over cut sides therefore
adds at least 2m from D to the bounds from B. Each side's dimension
can only increase from evaluation at zero to Q(y). The total lifted
span has dimension 4m by success. Subtracting it proves

    cut width >= number of bad split blocks.

An unsplit bad block with a single label instead precludes success.

## Finding many obstructions

Weight each label by its fraction of the first m by m cells. Either
one label has mass greater than 15/16, or some tree cut has both
masses at least 1/16. For the latter claim take a leaf of intermediate
mass if possible. Otherwise descend through children of mass above
15/16 until no such child exists. The larger child there has
intermediate mass.

Expose the first L=floor(m/256) blocks sequentially. In the remaining
s by s array the fraction of original cells removed is at most 1/64.
In the large-label case the dominant label still covers at least 7/8
of the array. In the cut case each side still covers at least 1/32.

In the large-label case choose two distinct random rows. The expected
number h of columns with both cells dominant is at least 3s/4, by
counting nondominant cells. In the cut case regard side membership
as a bit of density p. Two independent cells differ with probability
2p(1-p). Changing first the row and then the column shows that for
one direction the mean fraction of disagreements is at least
p(1-p). Conditioning on distinct indices only increases it. Transpose
if necessary. For two distinct random rows let h count columns
where their bits disagree. Then E h >= s/40.

In either case partition these h columns by the ratio of their two
scalars. There are at most q^2 classes. Two distinct columns in
the same class make a bad rectangle. In the first case it is
monochromatic in the dominant label. In the second it crosses the
cut. The conditional probability of the required obstruction is
at least

    E[(h^2/q^2 - h)/(s(s-1))] >= 1/(3200 q^2) = delta

for s >= 3200 q^2, by Cauchy-Schwarz and E h >= s/40. The two
orientations sample the same uniform rectangle.

Consequently the obstruction count X among the L draws dominates
a binomial with parameters L, delta. This follows by generating
each indicator using a fresh uniform number against its conditional
probability. In particular

    Pr[X <= delta L/2] <= exp(-delta L/8)

by the binomial lower-tail bound. A successful test of width at most
delta L/2 requires this event. In the dominant case it even requires
X=0. For example take c_q = delta/1024 and d_q = delta/8192 for
large m. A union bound proves the theorem. With l labels and a tree
chosen adaptively, take a union over at most 2^l possible balanced
cuts instead. For l=o(m) the same exponential conclusion holds.

## Checks and implications

Run `python widthbarrier.py` with SymPy. It enumerates the 512
split cases for bad sign rectangles up to relabeling, checking
cancellation or the dimension bound. It also checks 24 padded
instances with label reuse across blocks. The asymptotic argument
is a counting proof, not a conclusion from those checks. There is
no proof-assistant verification.

The argument separates two requirements. Keeping labels distinct
can prevent local cancellation but incurs width at a balanced cut.
Identifying all labels can eliminate width but leaves scalar
cancellations. A possible way outside this lower bound is to choose
the substitution after inspecting the colored instance. A useful
such rule still needs its own proof of nonvanishing.
