# No undressed graviton lift in the declared degree-16 mixed scalar family

## The new class and conclusion

Use the bound conventions for the invariant quadratic operator q, the
primitive degree-16 operator Omega, and s, with s=t^2 on the fixed ray.
For constant coefficients over C, consider

 L = c Omega(D)/256 + sum_(j=0..4) a_j s^j q(D)^(8-2j).

No nonzero operator in this six-dimensional span admits regular formal
continuations U_h(t)=h+O(t) for every independent undressed degree-16
65-dimensional graviton datum. All positive momentum corrections and
all theta degrees are allowed. This is a new mixed-family result, not
merely the conjunction of the two previously excluded pure families.
It is not a theorem for arbitrary mixed invariants, gauge subquotients,
compensators, derivative-dressed embeddings or other parents.

If c=0, the earlier complete scalar-polynomial obstruction applies.
For c not zero, divide by c and write A=Omega/256. At the normalized
non-null fiber the constraint is A+P(q^2), where P is a polynomial of
degree at most four.

## 1. What the exact matrix says

The entire bound integer matrix is divisible by 256. Its normalized entries
are integers of absolute value at most 3960. All 3140062 matrix coordinates
satisfy {q,A}=0. Every row and column at odd q is zero. The q=+8 and q=-8
spaces are each one-dimensional, and their complete joint A block is

       [ 0     3960 ]
       [ 3960  0    ].

There can be no additional entries out of this block, by anticommutation
and the measured one-dimensional extreme eigenspaces. Its square is
15681600 times the identity.

The original payload is input-major, so the matrix just used is transposed
relative to the original column action. The already bound signed particle-
hole involution J gives O J=J A and q J=-J q, with the same factor 256
understood. Since the new polynomial is even in q, the whole mixed operator
is transported by J. Odd-sector zeros and the extreme square are also
unchanged by transposition. The argument therefore applies in the original
realization, not only to a transposed kernel.

## 2. Why every required q sector must occur in the kernel

This implication, rather than a test of an uncorrected h at one momentum,
is essential. The prior exact graviton-descendant certificate gives three
members of the same primitive Lorentz irrep whose middle Lefschetz/Z
projections collectively have every q/t value -8,...,8.

The operator A+P(q^2) commutes with q^2. On the finite Clifford module q^2
is semisimple, with eigenvalues m^2 for m=0,...,8, so its kernel decomposes
by these eigenvalues. If the kernel misses m^2, then

 R_m(q,s)=product_(n in {0,...,8}, n not m) (q^2-n^2 s)

annihilates the entire kernel at s=1. The exterior/regular-Clifford bridge
transfers this statement column by column to the full regular module.

Over C((sqrt(t))), substitution theta -> sqrt(t) theta conjugates the
mixed operator on the ray to t^8 times its constant-fiber matrix. Each
summand has the same scaling: q^(8-2j) contributes t^(8-2j) and s^j gives
t^(2j). Thus any formal solution also obeys R_m(q(t),t^2)U_h(t)=0.
The identity returns to formal series by injectivity of localization.

Let Pi_m be the already defined momentum-independent primitive middle
projection onto a Z eigenspace with q(t)=+/-m t. It commutes with q(t).
Applying it to the last identity gives a nonzero constant times

 t^16 Pi_m U_h(t)=0.

This contradicts the nonzero Pi_m h supplied by the descendant certificate.
Consequently all nine squared-q sectors must occur if every graviton datum
has a regular continuation. This argument covers arbitrary formal repairs,
not only a finite ansatz or a selected raw image.

## 3. Odd sectors leave only one mixed coefficient

A is identically zero on odd-q spaces. For these spaces to contain kernel
vectors, P must vanish at 1,9,25,49. Therefore

 P(x)=b B(x),  B(x)=(x-1)(x-9)(x-25)(x-49).

This holds for complex coefficients as well as rational ones. It is not a
numerical fit. B(0)=11025 and B(64)=2027025, computed exactly on device.

## 4. Extreme and central sectors are incompatible

The extreme 2-by-2 block has a kernel after adding b B(64) times the
identity only if

 b^2 B(64)^2 = 15681600.

A nonzero q=0 kernel vector would then make A_0^2 have eigenvalue

 b^2 B(0)^2 = 15681600 * 11025^2 / 2027025^2
            = 78400/169.

But A_0 is an integer matrix, and so is A_0^2. A rational eigenvalue of an
integer matrix is an integer, by the rational-root theorem applied to its
monic characteristic polynomial. The reduced denominator here is 169.
This is impossible. Complex choices of b do not evade the argument because
the forced squared eigenvalue is the same nonintegral rational number.

Thus either the extreme sector or the central sector is missing, contrary
to the required graviton supports. No large correction-system solve and no
scan over the five polynomial coefficients are needed.

## Validation and bounds

All four modes pass with identical compact payload SHA256:
53b6506323b16867d93f942caf6cb25ea68c32521245df5a3631d0095e4753ab.
Memcheck 0.367802s, synccheck 0.291123s, normal 0.196714s, replay 0.194699s.
All matrix-coordinate, odd-row, odd-column, anticommutator and extreme-
block checks have zero residuals. The exact input matrix has its earlier
independent-construction and orientation certificates. This small new gate
does not add a separate changed-matrix replay. Its rational fraction is
proposed and reduced on device; the displayed small arithmetic is directly
checkable. Bounds 3960^2*11025^2 and 2027025^2 fit i64. The compact witness
exports the actual extreme row identifiers and all q multiplicities.

A zero operator imposes no constraint and is excluded from the conclusion.
A collection containing any nonzero member of this family cannot preserve
all these undressed data either. No broader completeness or irreducibility
claim is implied.
