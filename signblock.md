# Optimal three-pair sign filters for Exact Matching

A Pfaffian can lose a red count when terms of opposite signs cancel.
The [positive test](signhit.md) repairs the signs using three Walsh
characters per quadratic pair. Grouping pairs in threes saves one
character per triple. We show by finite exhaustion that **26 is
optimal for a universal three-pair filter**, even with arbitrary real
coefficients. The lower bound concerns the filter, not the complexity
of Exact Matching.

## Statement and attribution

For $x$ in $\mathbb F_2^{2h}$ put
$Q(x)=\sum_{i=0}^{h-1}x_{2i}x_{2i+1}$ and $f(x)=(-1)^{Q(x)}$.
Write $T_h$ for the least size of a set $S$ allowing

$$
P(x)=\sum_{j\in S} p_j(-1)^{j\cdot x},\qquad
f(x)P(x)>0\quad\text{for every }x.
$$

This is the Walsh monomial version of
[Srinivasan's problem, no. 23](https://www.cs.cmu.edu/~odonnell/papers/aobf-open-problems.pdf#page=10).
The **26-term upper bound and its tensor powers are prior work**.
See [NOELOO6, FORM-20164, revision 14a38ad](https://github.com/NOELOO6/unsolved-science-solutions/blob/14a38ad70b03296d29c4a82443a5bae6fd32a683/solutions/FORM-20164/inner-product-ptf-sparsity/README.md).
We give a small integer construction below so the upper bound can be
checked here without any external development.

**Results.** We obtain $T_3=26$ and $60\le T_4\le78$.
For a sign certificate with $h$ pairs the resulting deterministic
Exact Matching test needs at most

$$
26^{\lfloor h/3\rfloor}\,3^{h\bmod 3}
$$

signed Pfaffian coefficient queries. A [separate argument](signcube.md)
explains why one natural family of masks cannot improve the exponential
base even with larger blocks.

## A filter and its use

Write the two bits of a pair as the digit $x_{2i}+2x_{2i+1}$.
Thus $f(w)$ is negative exactly when digit 3 occurs an odd number of
times. Use $p_w=f(w)c_w$. For three pairs let $c$ be invariant under
permuting positions and simultaneously exchanging 1 and 2 in all positions.
All unlisted orbits have weight zero.

| Representative | 000 | 112 | 113 | 123 | 133 | 333 |
|---|---:|---:|---:|---:|---:|---:|
| Orbit size | 1 | 6 | 6 | 6 | 6 | 1 |
| Weight | 3 | 3 | 2 | 3 | 4 | 4 |

Direct substitution on 64 inputs gives the following complete check.

| $fP$ | 1 | 3 | 9 | 11 | 17 | 19 | 33 | 73 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Multiplicity | 17 | 18 | 6 | 7 | 6 | 3 | 6 | 1 |

Suppose the sign of each perfect matching $M$ with exactly $k$ red edges
in the chosen Pfaffian is $(-1)^{b+L(M)}f(x(M))$, with $L$ and the bits
of $x$ linear edge parities. Affine constants can be absorbed into $b,L$
by expanding the products. Multiply each such signed term by
$(-1)^{b+L(M)}$ times a copy of $P$ on each triple of pairs. Use
$1+(-1)^u+(-1)^v$ on each leftover pair $(u,v)$. The new contribution
is a product of positive margins. After expansion, each character is a
fixed set of edge sign flips, so the weighted sum of the degree-$k$
coefficients is positive exactly when the target is attainable.
This generally changes the number contributed by each matching.

The expansion can be streamed in polynomial space. A triple has
coefficient absolute sum 79, so weights and totals have polynomial
bit length for polynomial-size certificates. Deleting an edge
preserves the sign identity on surviving terms, allowing witness
recovery by repeated tests. For a given orientable cellular embedding,
take $h=g$ by the [surface sign identity and construction](signhit.md#surface-consequence)
using [Cimasoni and Reshetikhin, Theorems 4.1 and 5.1](https://arxiv.org/pdf/math-ph/0608070#page=14).
The resulting time is $O^*(26^{g/3})$. For general graphs one can use
the embedding-free certificate in the same note. Its $h$ can be large.

## A projection rule for supports

Call a set feasible when some polynomial supported inside it has the
required strict signs. Let $B$ be the polar form of $Q$, also used on
frequencies. Its matrix swaps adjacent bits and is its own inverse.

Feasibility is invariant under $j\mapsto Lj+a$ for any symplectic $L$
and translation $a$. Indeed $L^T$ is symplectic too. The function
$Q(L^Tx+b)+Q(x)$ is affine, and its linear part can be set to $a\cdot x$
by choosing $b$, since $B$ is nonsingular. Apply this change of input
to $P$ and multiply by the appropriate signed character.

For every $v\ne0$ and every bit $b$, take the frequencies in
$B(v,j)=b$ and identify $j$ with $j+v$. The resulting set in the affine
quotient is feasible for $h-1$ pairs in symplectic coordinates.
To see this, extend $v$ to a symplectic basis and put it first in
the last pair. Write the frequency as $(i,t,z)$, so $z=b$. The filter

$$
\frac{P(x',b,0)+(-1)^bP(x',b,1)}2
$$

has the desired strict sign on the first pairs. It retains only
frequencies with $z=b$ and uses only their projected indices $i$.
The quotient form is the standard one on these indices.

We use $T_1=3,T_2=9$ from the [elementary projection proof](signhit.md#limits-of-unrestricted-character-filters).
Call a four-bit set admissible if it has at least nine points and each
of its 30 affine hyperplanes gives at least three projected indices
after the same identification. This necessary condition is invariant
under affine symplectic changes.

## Exhausting three-pair supports

Suppose a feasible support has size at most 25. Pad it arbitrarily to
25, retaining feasibility. Let $m$ be its minimum affine hyperplane
occupancy. Projection gives $m\ge9$. If $m\ge11$ then all nonconstant
Walsh sums of its indicator have magnitude at most 3. Parseval gives
$64\cdot25-25^2=975>63\cdot9$, a contradiction.

Here is the full reduction used by [signlower.cs](signlower.cs).
An integer mask has bit $i$ set for point $i$. Indices run from 0 to 63
in the order $i+16t+32z$, with $0\le i<16$.

1. Normalize a minimum side to $z=0$. Write $A,B_0,C,D$ for the
   sets of indices $i$ at $(t,z)=00,10,01,11$, respectively.
   The projection $R=A\cup B_0$ is admissible of size 9 or 10.
   Enumerate all four-bit masks and mark admissibility. For masks of
   size 9 or 10 take orbit representatives by closure under
   $i\mapsto i+v(B(i,v)+b)$ for every nonzero four-bit $v$ and bit $b$.
   These affine symplectic maps extend by fixing the last pair.
   It suffices to use the subgroup they generate.
2. Split each representative into $A,B_0$ in all ways with
   $|A|+|B_0|=m$. The intersection has size zero or one. For each
   four-bit $v$, the shear
   $(i,t,z)\mapsto(i+zv,t+B(i,v),z)$ preserves the form by direct
   expansion. It preserves $R$. On $z=0$ these actions compose by
   adding their parameters. Allow also $t\mapsto t+1$ and minimize
   $(|A|,\mathrm{mask}(A))$ lexicographically. We can still order
   $C,D$ by the same key via $t\mapsto t+z$.
3. Any two slices form a hyperplane, with projection their union,
   since every pair of distinct last digits forms an affine line.
   Thus each pair has size sum at least $m$ and admissible union.
   In particular $m-|A|\le |C|\le\lfloor(25-m)/2\rfloor$.
   Loop over all $C,D$ of total size $25-m$ satisfying these tests.
   Repeat the pair tests after every shear. The two unions within
   a fixed $z$ stay admissible automatically, up to translation.
4. For directions $1\le v<32$, $v\ne16$, also check both side
   occupancies and both projected sizes directly against $m$ and 9.
   Using just a subset of directions here is sufficient for exclusion.

The table gives the survivor counts before the final dual test.

| $m$ | 1911 | 1915 | 1919 | 1983 | 6014 | 6077 | 7918 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9 | 198 | 24 | — | — | — | — | — |
| 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

For each survivor form $F_{xj}=f(x)(-1)^{x\cdot j}$ for $j\in S$.
The checker constructs a nonnegative nonzero integer vector $y$ with
$F^Ty=0$. Such a vector contradicts $Fp>0$ for **all real** $p$.
There are 204 certificates of total mass 12 and 18 of mass 36.
This proves $T_3\ge26$ by computer-assisted exhaustion.

For reproducibility, the search starts at the constant $2^{28}$ and
applies $u\mapsto\max(0,u-\lfloor FF^Tu/64\rfloor)$ entrywise
for 320 iterations. Normalize the peak to 1 or 2 and round to integers.
This merely finds candidate witnesses. Each witness undergoes a direct
integer sign and orthogonality check, with failure fatal. No convergence
assumption or numerical feasibility tolerance enters the proof.

## Consequence for four pairs

A set of size at most 59 could be padded to 59 and translated to make
the xor of all its points zero, since 59 is odd. Write $W_v$ for the
sum of $(-1)^{B(v,j)}$ on that set. For $v\ne0$ both sides contain
at least 26 points. The xor condition gives $W_v\equiv59\pmod4$.
Hence $W_v\in\{-5,-1,3,7\}$ and $W_v^2\le2W_v+35$.
By orthogonality $\sum_{v\ne0}W_v\le256-59$. But Parseval requires

$$
59\cdot197=11623\le2(256-59)+35\cdot255=9319,
$$

which is impossible. Tensoring the three-pair and one-pair filters
gives the upper bound 78.

## Reproduction and scope

Run in PowerShell 7 with Python 3.10 or later, assertions enabled.

~~~powershell
python signblock.py
Add-Type -Path ./signlower.cs -CompilerOptions '/optimize+'
[LowPTF]::Main()
~~~

[signblock.py](signblock.py) uses [signhit.py](signhit.py) for
embedding-free certificates and exact Pfaffians. It checks all block
inputs, the line certificate in the companion note and 375 graph
targets against explicit matching enumeration, including a six-pair
case. It extracts each balanced digit before multiplying by its
weight. The code does not construct surface orientations.
The proofs here have no proof-assistant formalization.

The universal filter has to work at every parity pattern. A particular
graph may realize very few. The lower bound does not exclude fewer
queries on such a domain, adaptive tests, or a polynomial algorithm
for unrestricted Exact Matching.
