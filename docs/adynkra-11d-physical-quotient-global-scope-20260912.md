# Global scope of the constrained physical quotient

September 12, 2026. Algebraic consequences of the existing certificates;
no additional GPU rank run is claimed.

## 1. Keep three modules distinct

Let R=k[p_0,...,p_10]/(p squared), with k of characteristic zero, let m be
the origin ideal, and let X=Spec(R) minus the origin. Retain the established
scalar source C, its supersymmetry action A, and its curvature map F_C.
Define

```
G = ker(F_C),
M = im(F_C) isomorphic to C/G,
Pbar = {v in R^5115 : v|_X is a section of the physical bundle P}.
```

P is the Euler-solution/gauge physical curvature bundle, not ker(F_comp).
M is a finite torsion-free polynomial module because it is a submodule of
the finite free curvature module. Pbar is likewise a finite submodule.
Both restrict to the same rank-256 bundle P on X. Normality and extension
of regular scalar functions identify Pbar with Gamma(X,P).

The earlier construction proves M|_X=P. It does not by itself prove
M=Pbar at the singular origin. That distinction must not be dropped when
writing a global exact sequence.

## 2. A complete supersymmetry commutant result

The 32 physical charges have a sixteen-dimensional radical on X. Their
active Clifford algebra acts as the full endomorphism algebra of the
256-dimensional physical fibre, as established by the exact closure,
radical-action, and physical comparison checks.

Let K=Frac(R). The same statement holds generically:

```
A_K acts on M_K through Mat_256(K),
End_(A_K)(M_K)=K.
```

One way to descend from the complexified fibre proof is to use the
rank-65,536 active Clifford algebra. It is central simple in even
nondegenerate dimension sixteen. Its unital action on a 256-dimensional
K-space is injective by simplicity, hence an isomorphism by dimension.
No choice of a global Clifford diagonalization is needed.

Every A-linear polynomial endomorphism of M therefore acts generically
by a scalar f in K. If f M is contained in M, finite generation gives
an integral dependence relation for f: write its action on finite module
generators as a matrix over R and apply that matrix's characteristic
polynomial. The resulting monic polynomial annihilates the faithful
module M, so it annihilates f in K. Since R is normal, f belongs to R.
Conversely every element of R acts centrally. Therefore

```
End_A(M)=R,
End_A(Pbar)=R.
```

These statements concern ordinary commuting endomorphisms, in particular
all even supersymmetry endomorphisms relevant to a splitting. They do not
assert that odd supercommuting operators have the same description.

There are no nontrivial polynomial supersymmetry projectors on M or
Pbar, with arbitrary derivative and component mixing allowed. Lorentz
equivariance was not needed. If it is also required, scalar endomorphisms
must be Spin-invariant functions on the null cone, hence constants,
because the nonzero complex null cone is a single orbit.

This is a complete commutant statement for the constructed physical
quotient, not a search limited to selected repeated Lorentz blocks.

## 3. The exact irreducibility statement available

Call a submodule N of M torsion-saturated when M/N is R-torsion-free.
An A-invariant such submodule has generic fibre either zero or M_K,
because M_K is a simple active Clifford module. In the first case N=0
by torsion-freeness. In the second case M/N is both torsion and
torsion-free, so N=M. The same proof applies to Pbar.

Thus M and Pbar have no nonzero proper torsion-saturated invariant
submodules. This is a precise extension of physical-fibre irreducibility.

For Spin-equivariant submodules one can use the weaker origin-saturation
condition. A nonzero invariant submodule has full generic rank. Its
torsion quotient has Spin-invariant closed support. That support cannot
contain any point of X without containing the entire nonzero null orbit
and its closure. Therefore the quotient is supported only at the origin.
Origin saturation then forces the quotient to vanish.

Do NOT replace either statement by literal simplicity as polynomial
modules. For example,

```
0 != m M != M
```

is supersymmetry- and Spin-invariant. Properness follows by Nakayama at
the origin; M has positive rank and therefore a nonzero localization
there. Such a submodule changes the origin-supported quotient, not the
physical nonzero-momentum fibres. More generally central momentum ideals
produce invariant submodules of field modules.

This distinction is compatible with the different field-module and
particle-representation meanings discussed in
[Canonical Supermultiplets and Their Koszul Duals](https://link.springer.com/article/10.1007/s00220-024-04990-z).

## 4. Explicit control of the remaining origin defect

The certified chart-section formula has a polynomial numerator

```
Lnum_n = ell_n^18 L_n : R^5115 -> J^2,
F_C Lnum_n(v) = ell_n^18 v for v in Pbar.
```

The second identity holds on the chart, hence globally by torsion-freeness.
Consequently every ell_n^18 kills Pbar/M. Use the ten null charts in the
quadric refinement. Its monic normal-form argument gives

```
m^172 subset (ell_0^18,...,ell_9^18).
```

It follows that

```
m^172 Pbar subset M,
Pbar = (M :_(R^5115) m^172),
m^172 (Pbar/M)=0.
```

For the reverse inclusion in the saturation equality, if m^172 v lies in
M, then at every point of X some chart form is invertible, so v lies in
P there. Hence v belongs to Pbar by definition.

This is an explicit finite origin-thickness bound, not a proof that the
cokernel vanishes. In particular, an annihilation exponent is NOT an
absolute degree cutoff for testing zero cokernel unless generating
degrees have also been bounded. No regularity theorem is being inferred
from consecutive zero computations.

## 5. The resulting exact statement

With the finite constrained gauge-parameter map K_src already constructed,
there is an exact sequence

```
V_g --K_src--> C --F_C--> Pbar --> T --> 0,
im(K_src)=ker(F_C),
T=Pbar/M, supported at the origin, m^172 T=0.
```

On X this ends at P with T=0, and its physical fibres are the irreducible
44+84|128 supergravity module. Globally the image M has scalar commutant
R and no proper saturated invariant piece. The source-to-physical sequence
is nonsplit as a supersymmetry sequence, even at nonzero null momentum.

The theta-28 obstruction separately proves that this fixed constrained
curvature map has no ambient polynomial extension. Neither fact is an
off-shell formulation or an irreducible decomposition of the raw scalar
superfield.

## 6. What not to recompute

The existing September 11 local-versus-rational splitting proof already
excludes all polynomial-local projectors on the raw scalar U. Its proof
uses the exterior regular module at p=0 and constant rank of idempotents.
There is no need to rediscover it by a repeated-block search. A connected
graded-algebra proof gives the same result: deg(Q)=1, deg(p)=2, A_0=k;
an idempotent with zero scalar term cannot equal its square at its lowest
nonzero degree, and the scalar-one case reduces to that case using 1-e.
This also works over the homogeneous mass-shell quotient.

Useful remaining questions must change the object: determine the finite
origin defect if zero-momentum completion is required, obtain a practical
free gauge presentation if needed, or change the off-shell target/source
category. None is answered by extending the already closed projector or
fixed-map ambient searches.

## Evidence and provenance

This argument uses the current 28-suite audit, especially physical
Clifford closure, scalar comparison, polynomial curvature action,
source saturation, and the covariant chart-section normalization.
The new exponent 172 uses the same ten-chart monic normal-form proof
that gave the source/gauge exponents 152 and 652. It requires no new
unverified chart or GPU arithmetic.

Normality and Hartogs extension are used with the hypotheses in
[Serre's criterion](https://stacks.math.columbia.edu/tag/033P) and
[the algebraic Hartogs remark](https://stacks.math.columbia.edu/tag/0BCS).
