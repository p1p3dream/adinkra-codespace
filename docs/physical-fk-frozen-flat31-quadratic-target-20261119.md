# The complete quadratic PBW degree-31 strict flat target

The pure PBW degree-31 strict flat three-form target has no elements
of momentum degrees zero or one. Its quadratic part has dimension
**3,552** and consists of two irreducible Spin representations:
the 32-dimensional spinor and the 3,520-dimensional
gamma-traceless three-form-spinor. Both statements concern the
full polynomial null shell, not its individual fibers. **Both
quadratic representations lift through the unchanged frozen source.**

## Why the longitudinal component vanishes

At a nonzero null momentum decompose the closed three-form as
$A=p\wedge(C+n\wedge b)$ using the
[literal null equations](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-reduction-at-every-radical-degree).
They force $b$ to have all 16 radical factors. In pure total
PBW degree 31 it therefore has active degree 15. The radical
part of $C$ has degree either 15 or 16. The $PY$ term in the
second null equation has active degree 16: it wedges the missing
radical factor in degree 15 and vanishes in degree 16.

The active derivative of $b$ has active degrees 14 and 16.
Nothing in $PY$ can cancel its active degree-14 part. The
operator $I-W_9T_9$ is invertible and acts only on the external
vector-spinor labels, so all active derivative contractions of
$b$ vanish individually. Their bracket is nondegenerate.
An exterior degree-15 tensor killed by every active contraction
is zero. Hence $b=0$, and the longitudinal contraction
$\iota_p A$ vanishes identically on the full reduced shell.

The same PBW-degree comparison eliminates $b$ at any pure
degree greater than 16: its active contraction lowers the total
degree by one, while $PY$ raises it by one. Below degree 16,
$b$ cannot carry all 16 radical factors in the first place.
Degree 16 itself is not covered, and this argument does not
apply to combinations of different PBW degrees.

## A complete polynomial calculation

Write $E=p\wedge$, $I=\iota_p$, and use the invariant spin
pairing and volume to identify a PBW degree-31 coefficient with
a spinor. The [polynomial Koszul identity](physical-fk-frozen-flat-top-volume-gauge-20261119.md)
gives $A=EI B$ because both $EA$ and $IA$ vanish. Thus
momentum degrees zero and one vanish, and at degree two $B$ is a
constant element of $\Lambda^3 V\otimes S$. The map on constant
three-forms is injective because it is equivariant and nonzero on
that irreducible representation. Injectivity persists when the
constant spin coefficient is included.

For $A=EC$ with $C$ transverse, the remaining literal matter
condition is $\Gamma$p$T_9 C=0$. It can be tested without a
chart using $\Gamma$p$T A=0$: the Clifford trace identity is
$T(EC)=\Gamma$p$C-E TC$, and exterior multiplication by $p$
is injective on a transverse one-form. All these maps are
polynomial and equivariant. The harmonic representative for
each cubic polynomial was computed exactly by reducing the
time Cartan coordinate squared against the null quadric.

| Constant donor irrep | Nonzero harmonic residual coefficients on a highest vector |
|---|---:|
| 32 | 0 |
| 320 | 350 |
| 1,408 | 128 |
| 3,520 | 0 |

The two zero cases can also be checked algebraically. The spinor
copy is the Clifford three-form. Its flatness follows from the
Clifford anticommutator. On the 3,520, $TB=0$, hence $T IB=-I TB=0$.
It follows that $\Gamma$p$T EIB=p^2 IB=0$ on the null shell.
The highest vectors and their separate characteristic-zero
residuals cover all 5,280 dimensions of the constant donor.

## Exact source image

The [32-dimensional image certificate](physical-fk-frozen-flat-spinor31-gauge-20261119.md)
verifies all 20,416 anchor rows. For the 3,520, the highest donor is
$v_1^+\wedge v_2^+\wedge v_4^+\otimes\chi_+$ at $p=v_4^-$.
The target is normalized to two in its single highest three-form
coordinate, with zero metric quotient. It is the actual covariant
three-form target under the corrected lowering convention.

The complete first two momentum degrees of source contain 92
covariants: 11 at frame PBW degree 30, 79 at frame PBW degree 28,
and two at scale PBW degree 29. The root equations were solved in
characteristic zero and the rank independently attained over 257.
A combination of 58 of those covariants satisfies **all 93,690
literal anchor rows**, including 46,044 three-form and 47,646
metric quotient rows. The RTX 4090 evaluated both embeddings at
seven split primes. Exact Gaussian reconstruction used a modulus
product larger than twice the checked bound; literal parity at 257
and exact substitution verify the solution. The receiver includes
every Cartan-allowed literal row, not just rows with full radical
support or a momentum factor in the form slots.

The [cyclic tensor presentation](physical-fk-frozen-six-physical-anchor-packets-20261119.md#evaluation-at-opposite-weights)
extends the exact root-constrained anchor inputs to polynomial
covariants. In each homogeneous output band, agreement on the cyclic
tensor proves the polynomial identity on the full null shell. In
particular, matching the literal $A$ and zero metric quotient proves
flatness and zero Riemann without assuming that every trial source
already has vanishing curls.

Thus the **target and image dimensions are 0, 0, and 3,552**
in momentum degrees zero, one, and two at pure PBW degree 31.
All polynomial multiples of these quadratic families lift by central
linearity. Multiplying a lift by $q^{n-1}$ also lifts its last-layer
target modulo $q^n$; this is not an off-shell lift with nonzero
reduced value.

The result does not cover new higher-degree generators, other PBW
degrees, or cancellations between distinct PBW degrees. It does
not supply an independent off-shell $K$.

[Complete classification, both image receipts, and replay data](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat31-quadratic-threeform-spinor-20261119/).
