# Two stronger vertex bounds on the actual single117 inventory

These are **character minima**, not measured dimensions of the selected
lattice. The hypotheses are those of [GAUGE-JUMP](GAUGE-JUMP.md) and
[INVISIBLE117](INVISIBLE117.md). They require only the generic inventory,
covariance and a finite field module. No kinetic pairing, grading,
extra rank probe or assumption about a free resolution is used.

| Necessary quantity | Earlier bound | New bound |
|---|---:|---:|
| d, rank loss of the incoming gauge matrix at zero | 42,966 | **58,672** |
| dim K, common kernel at zero of all regular gauge-invariant component rows | 66,781 | **586,663** |

The two new minima **cannot occur together**. These are bounds on
different spaces. In particular, do not add them or interpret either
as a count of propagating polarizations. The proofs are independent
of the original lower bounds and supplement the audited notes.

## A. Contract

Work over a characteristic-zero splitting field for characters. Use
doubled orthogonal coordinates. Write R for restriction from B5
to D5, grouping the two last signs as one column when nonzero.
A column then costs the sum of both dimensions. The
[marked generic copy](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
has D5 character

    H = exterior(half-spinor) times (3311+1 plus 3311-1).

Here the last factor means exactly two 560s, not two copies of the
whole eigenspace. The full exterior character is unchanged on
dualizing the half-spinor; H therefore groups both signs.

Write k for the B5 character of K and a for the vertex complement
to K. Both are honest. Let g be the generic relation image on the
line from a minimal cover. The visibility lemma gives

    R(a+k) = H+g,      0 <= g <= Rk,      dim g = d.

All inequalities are coefficientwise. The upper bound is projection
of the relation image to K by a unit minor, not injectivity of the
base change of a syzygy. Equivalently for r = Rk-g,

    0 <= r <= Rk,      H = Ra+r.

The generic relation image and r group both signs by these equations.
Every module under consideration satisfies this relaxation. Feasibility
of characters alone does not produce a module.

## B. Upstream trace and inverse

Put h = L H, where L inverts R on signed-paired characters. The
coefficient of Lc at a dominant B5 weight y is

    sum over binary five-tuples e: (-1)^sum(e) c[y+2e].

Omit nondominant indices. Indeed multiply the D5 alternating
numerator by the ratio of positive-root denominator products,
one factor (1-exp(-e_i)) per short root in ordinary coordinates.
The coefficient at y tests y+2e in doubled coordinates. After
adding doubled D5 rho = (8,6,4,2,0), these indices are weakly
decreasing and nonnegative; ties of shifted coordinates are singular.
Otherwise the dominant term reads exactly the indicated positive
last-sign coefficient, counted once, not the sum of the two signs.
Equivalently the inverse is triangular subtraction of interlacing
restrictions, each with leading coefficient one.

[Direct calculation](ten_jump117_dual.rs): form the exterior character
from the sixteen signed weights of a half-spinor, verify the other
half gives the same sum, and apply the D5 Weyl numerator to the
two 560s. Signed permutations sort absolute shifted coordinates;
ties vanish, and the parity of negative signs fixes the last sign.
The reader checks R h = H and dimension 73,400,320. An independent
route takes only column 33111 of [the character table](c1_prices.log)
and uses interlacing and triangular subtraction, not that numerator.
For the 13 relation types of a **different** object, the matched
cokernel, see the separate [units check](ten_117_units.log).

## C1. Gauge certificate

The inequalities are g >= 0 and h + Lg >= 0. Use the following
nonnegative dual coefficients q and primal g, zero elsewhere.
Each five-entry label groups signs on the D5 side.

| weight | q on B5 | g on D5 |
|---|---:|---:|
| 2,0,0,0,0 | 10 | 1 |
| 3,1,1,1,1 | 288 | 2 |
| 3,3,3,3,1 | 3168 | 1 |
| 4,0,0,0,0 | 64 | 3 |
| 4,2,2,2,0 | 1782 | 1 |
| 4,4,4,4,0 | 10692 | 1 |
| 5,1,1,1,1 | 1728 | 1 |
| 10,0,0,0,0 | 1782 | 1 |
| 11,1,1,1,1 | 41184 | 1 |

The [first reader](ten_jump117_dual.log) checks L-transpose q
costs at most column dimension everywhere. The [second](ten_117_primal.rs)
verifies it by triangular recurrence for all 924 dominant sign-grouped
columns through 13; the formula for L gives zero beyond. Thus

    dim g >= q . Lg >= -q . h = 58672.

The displayed g reaches this bound with h+Lg honest. For this
relaxation one may put a=0, k=h+Lg. Moreover, only the nine displayed
columns have tight cost. At equality h+Lg vanishes on the nine q
rows, fixing g uniquely by triangularity.

## C2. Visibility certificate

From a = h-Lr >= 0, any row set J with sum of h equal to -b < 0
requires at least b from the positive coefficients of minus the sum
of those L rows on r. Keep only columns in H since r <= H.
Use the following prices; a row sum is taken **before** discarding
negative coefficients.

| B5 row or sum | b | price per unit |
|---|---:|---:|
| 40000 + 42000 | 3 | 275 |
| 42220 + 44440 | 1 | 4290 |
| 44440 | 1 | 28314 |
| 33331 | 1 | 4224 |
| (11,1,1,1,1) | 1 | 457600 |
| top cut below | 1 | 91410 |

Top cut: r must contain at least one D5 type with first coordinate
10 and second coordinate at least 4. Otherwise the part of Lr at
first coordinate 10 and second at least 4 vanishes. At that height
h has exactly the four positive rows with transverse labels
4000,4200,4220,4222, one each, and minus one scalar. Thus a must
contain all four. But the restrictions of those four together
exceed H by the scalar at height 10, since no higher even type
enters. This contradicts Ra <= H. See [the explicit high rows](ten_visibility117.log).

Add the six prices on every applicable column, using the indicated
positive multiplicities. Since r <= Rk, it is enough to bound the
sum charged on the restriction of each B5 type by its dimension.
The [independent reader](ten_v117_independent.rs) does just this
for all 504 types with first coordinate <= 10 even or <= 11 odd,
with [zero failures](ten_v117_independent.log). This list suffices:
any larger first coordinate can be reduced to the parity cap without
losing charged columns since H stops there. If the second coordinate
already exceeds that cap, there are no charged columns. At fixed
remaining coordinates dimension increases with the first. Therefore

    dim K >= 3*275 + 4290 + 28314 + 4224 + 457600 + 91410 = 586663.

The [first route](ten_vcover117_sums.rs) instead minimizes an
integer covering problem by capped demand vectors. Each type
contributes the column counts on its restriction, capped by the
required demand, and only the cheapest type per vector is needed.
The number of copies in a minimal cover is at most the sum of the
demands, since every retained copy must contribute a unit not
already covered. The [saved witnesses](ten_vcover117_sums.log)
reach 124839 even and 461824 odd. The six tight B5 types are

    42222, 44444, 60000, (10,4,0,0,0), 33333, (11,3,1,1,1).

Taking one of each actually admits r with both a and g honest,
as verified from the explicit r in [the primal check](ten_117_primal.rs).
Its d is 97524. The [output](ten_117_primal.log) checks both minima
separately, not a simultaneous minimum.

In fact equality for K permits only the six tight types. The odd
part needs one (11,3,1,1,1) by the last odd row; a second exceeds
the total. Of these six types only that one restricts to 31111,
with multiplicity one. But equality for d needs two copies there
and g <= Rk. This proves noncoincidence.

These certificates sharpen the obstruction even when the field
module is allowed to change. They do not give a basis for the
literal raw kernel, nor an improvement to the first-normal kinetic.

[The join](ten_117_join.rs) compares all 113 signed B5 rows and
124 grouped D5 types across the two routes, coefficient by
coefficient. Its [log](ten_117_join.log) also verifies the odd
equality capacity. None of these new checks depends on the
seven-key enumeration.
