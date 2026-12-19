# A two-entry strict bracket obstruction

Under the same hypotheses as [DESCENT509](DESCENT509.md),

    rank_T C >= 517 · 65536 = 33,882,112.

This concerns a nonzero free quotient of the ordinary incoming module,
not the size of the kernel and not a construction. The new input is
a failure of the *first derivative* of a strict bracket, not of its
value on a nonzero-null wave or of any homotopy identity.

## Which charge arrows can touch the spinor?

The sole inventory at 509 has the following vertex multiplicities
([axis calculation](ten_509.log), [independent check](ten_517_audit.log)):

    type    1   V   55  165  330  462    S   320  1408  4224
    count   0   1    0    1    1    0    1    1     2     1

The nonzero invariant word f0 of [SPIN12-GATE](SPIN12-GATE.md)
requires a repeated head, hence 1408. If 4224 were also a head,
the following argument must allow it as a source as well.

In fact the following argument treats both possible head summands
independently. Work in gr_J M only to locate the arrows, not to
differentiate. Write T for a multiplicity-one output, V or S, at
depth k. On some irreducible head Y there is a nonzero map

    Lambda^k S tensor Y -> T

from successive charges, since the associated graded is generated
by its head. This is primitive on the k letters: a trace is obtained
by applying f0 last, and f0 has zero projection to a singleton.
Thus k<=16. On the invariant tensor in Lambda^k S tensor T* tensor Y,
the mean Casimir on one letter paired with T* is

    55 + q(T) + (q(Y) - q(T) - mean q(Lambda^k))/k.

Indeed sum the k pair interactions between the letters and T*;
the total action on those k+1 slots has Casimir q(Y). Alternation
makes the k expectations equal. Here and below a mixture uses
the convex mean of the Casimirs on the actual k-letter constituents,
not a choice of one component for the full tensor. The pair factors
through the dual of the preceding layer because one can take the
chosen letter last.

For V, q=40. Possible k are 3,5,11,13,15. For both head types,
every possible mean lies strictly between 55 and 99. The two types
in S tensor V are S and 320 with precisely those Casimirs. Thus both
occur at depth k-1. By uniqueness neither can be hit **from** V even
by an arrow jumping depths. V is in the socle, so k>=9 by restricting
to nine exterior-free charges. Only 11,13,15 remain.

For S at depth k-1 in 10,12,14, the analogous mean is strictly between
96 and 112. The possible preceding types in S tensor S are exterior
powers of V through degree five, each once. The table eliminates
0,2,5, and V is already at k. Thus both 165 and 330 are needed at
k-2. This proves that in the **actual** vertex module the only outgoing
arrow from S is to V, and the only incoming arrows are from 165 and 330.

All windows are checked by [Newton recursion](ten_v509.log) and
[independent subset counts](ten_517_audit.log): intersect the primitive
k-letter types with Y tensor V or Y tensor S. For the former allow
the same weight or one doubled-coordinate step ±2, and for the
latter ±1 in every coordinate. Using supersets is safe here.

## Two rows of the differentiated relation

In a regular equivariant frame take A_s=Q_s(0), B_s the derivative
along the eleventh unit vector p. Strict closure requires

    A_s B_t + B_s A_t + A_t B_s + B_t A_s = 2 J(s,gamma(p)t) I.

Project from the unique S to itself. With orthogonal Clifford words
gamma_I, p last, the only possible contributions are arbitrary multiples
of the six columns

    sum_I eps(I) gamma_I s J(t,gamma_{I xor p} a) + (s exchanged with t)

where a is the input spinor, eps(I) the product of axis squares,
and each column fixes (|I|, p in I) as

    (0,no), (2,yes), (3,yes), (3,no), (4,yes), (4,no).

Indeed B_s A_t goes through V, giving the first two columns by
scalar and two-form coupling of p with V. A_s B_t goes through
exterior degree 3 or 4. Tensoring with p allows the preceding and
following exterior degrees by wedge and contraction; the hook cannot
couple to S tensor S. Clifford words of lengths zero through five
give the full decomposition: products are trace orthogonal by
anticommutation and the dimensions sum to 1024. Reordering p and
raising the intermediate index change only fixed column factors.

In the [five-bit frame](neutral.rs) set x=mask 0, y=mask 31.
Read output x in (s,t,a)=(x,x,y), then (x,y,x). The results are

    six free columns                 required
    -2  0   10   0  0  -20              0
    -1  0    5   0  0  -10             -2

The first row minus twice the second gives 0=4. This holds even
allowing independent coefficients for the six routes. The
[direct calculation](ten_spinjet.log) and [monomial audit](ten_spinjet_audit.log)
also test an extra scalar channel, whose contrast is 4 rather than
zero: dropping the roster premise would invalidate this separator.

One can see the proportionality without numbers. In the first
summand gamma_I x can read x only when the ten spatial bits are
in matched pairs. For every listed column with that property the
inner word has degree 1, 2 or 5, hence its bilinear is symmetric.
The exchanged term in the second row would have to take y to x,
flipping all five occupations with a word of length at most four.
It vanishes. The required entries differ since gamma(p) is parity
and x and y pair nontrivially.

Finally [full inventories](ten_band.log) and [independent fixed-size
enumeration](ten_next_band.log) have no survivor from 510 through
516 before this additional jet test. This proves only the stated
floor, not strict irreducibility or the existence of a deletion.
