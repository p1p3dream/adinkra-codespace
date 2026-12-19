# A null-ray test for a further quotient of the ambient field module

**Result.** A strict covariant quotient of the ambient pure-spinor
field module that transmits the two ordinary bosonic wave sectors
cannot be proper under the vertex and parameter bounds below. In
the ordinary first-symbol class the transverse three-form alone
suffices. This tests the actual quotient map, not whether an unrelated
presentation happens to have 256 states.

## Assumptions and conclusion

Work over the characteristic-zero complexified local completion T
with the 32-charge order H as in [the comparison](README.md).
Take N = coker D_2 of the ambient pure-spinor complex, after gauge
and before equations, with its stated [finite comparison and
resolution premises](../../../../adynkra-11d-finite-koszul-comparison-20260913.md).
Let g:N -> M be a regular even Spin(11)-covariant H-map. No assumption
of a finite H-resolution of M. Write M0=M/mM. Suppose:

* M has a covariant outgoing map E to equations. After setting
  p=t l on the tested nonzero null direction l, the equation target
  has no t-torsion (e.g. free equations). At the vertex ker E(0)
  is the ordinary Spin type Sym² V + Λ³ V + V tensor Σ, or a
  subrepresentation thereof. Not just an upper bound of 583 on dimension.
* Along that ray after inverting t, g takes the ordinary transverse
  44 and 84 to solutions and is nonzero on each. This is necessary
  if the old waves survive by this map. Independent new waves do not count.
* The first two positive T-Betti numbers of M are at most 98 and 11.

Then **if g is surjective it is an isomorphism**. In particular the
[earlier rigidity argument](../gauge_rigidity/LIFT.md) need not assume
that all 583 old classes inject at zero. No self-pairing is required.

Alternatively take M in the ordinary Tor and first-symbol class of
[UNIVERSAL](UNIVERSAL.md), with either value of the parameter charge
arrow and with the usual parity. Require transmission of the 84 only.
Then **g is a split injection over H** even without surjectivity.

## Why a positive-order wave cannot hide in the quotient

Choose a Witt plane l,l' and transverse nine-space X. Use the torus
with l of weight +1, l' of weight -1 (use the double cover for
spinors). Constant transverse traceless h and transverse three-form
A solve the ordinary equations at every p=t l: p², divergences and
the metric trace vanish. Gauge terms carry a longitudinal index,
so neither transverse sector is lost for t nonzero. Map these
representatives into N by the component-to-source chain map
Phi = epsilon sum (-h_K V_K)^j i of the finite comparison, with
h_K the Koszul contraction and V_K its perturbation. The formula
uses invariant contractions and the covariant component differential.
Only this underlying covariant complex comparison is used, not a
strict transfer of the charges. Equivalently one may use its
equivariant minimal complex after cancellation. The vertex images
are in the traceless metric and three-form parts of the marked
symbol space, since Phi(0) identifies the ordinary fields and the
coefficient images of their gauge gradients span them.

Let x(t) be the resulting family after g for either transverse input
type P, of boost weight zero. Work in L = M tensor_T k[[t]], with
p=t l. The hypothesis gives x nonzero in L after inverting t.
Also E x=0 already over k[[t]], by torsion-freeness of the equation
target. Take the largest n for which the entire image lies in t^n L.
It exists by separation of finite modules over k[[t]]. Divide any
generator as x=t^n y in L. Then E y=0, without needing L itself
to be torsion-free. Thus the nonzero leading coefficient in
t^n L / t^(n+1)L comes from ker E(0) by multiplication by t^n.
Possible ambiguities in y give a quotient, not new spin types.

For clarity, the torus element sending l to s l acts on sections
by x(t) -> s acting on the fibre of x(t/s). Hence t^n has weight
-n, and a wave of input weight h needs a coefficient of weight
h+n. Since Spin(9) times the torus is reductive, a nonzero leading
map requires a copy of P at that weight in ker E(0), even if the
map from the vertex kernel onto its image has a kernel.

At positive boost the only integral weights of the ordinary
vertex kernel are +1 with types 9+36 and +2 with type 1.
Indeed V=X+1[1]+1[-1]; expand the symmetric square and exterior
cube. The spinor terms have half-integral weights. Neither 44 nor
84 can occur. Thus n=0 in each transmitted sector. This is a
one-ray argument, not a specialization of sheaf cohomology on the
whole null cone. It does not contradict the [zero image from
cone cohomology](../../p05_117_origin_ordinary_comparator_20261209/README.md).

There can be other 84s in the large N0. Their absence is neither
assumed nor needed: the tested family is g Phi(A), not an arbitrary
preimage chosen by surjectivity. Phi(0)(A) lies in the marked 165:
it is a d-cycle, and in coker d_2 the degree-three cycles are exactly
the ordinary cohomology, spanned by the stacked symbol images. The
transverse inclusion in Λ³ V is the boost-zero 84. In particular,
if g0 kills that 165 then this specific family is divisible by t,
contradicting n=0. The same argument uses Phi(0)(h) in the 65.

## Two-sector argument using only the two budgets

By Spin(11) irreducibility, g0 is injective on the marked traceless
65 and the 165, with disjoint images. The trace need not be marked.
Write g_i for Tor_i over T, and b_i for the stacked linear terms
of the minimal T differentials. Naturality gives

    b_i(M) g_i = (1 tensor g_(i-1)) b_i(N).

On the 11 and 55 parameters the right side at i=1 is injective.
For the metric, choose momentum index i different from parameter j
in an orthonormal frame and read the off-diagonal ij slot; removing
the trace never affects this read. For the form, wedge a basis pair
with a third, distinct direction. Thus g_1 is injective on these
two irreducibles. It cannot kill the remaining irreducible spinor:
the [source parameter charge](ARROW.md) has nonzero component from
the spinor to the 55. Commutation on Tor would kill that image,
impossible since the vector and 55 cannot cancel. This argument
does not infer an action on M from its Betti numbers.

Hence g_1 is an isomorphism by the first budget. The stacked wedge
b_2(N) is injective, so g_2 is an isomorphism by the second.
For a surjection the Tor sequence now makes ker g momentum-free
with injective vertex fibre. By [the coinduction lift](../gauge_rigidity/LIFT.md)
its inclusion lifts through the free H field cover of N, because
the cover kernel has finite H-projective dimension. At zero momentum
the cover's exterior socle is killed on passage to N0. A nonzero
kernel would have a nonzero exterior socle in its fibre, contradicting
injectivity. This proves the first claim.

## One-sector argument allowing an infinite constrained tower

If g_3=0, naturality at index three kills g_2 on the coefficient
span of p, namely all V. At index two it then kills g_1 on Λ² V.
At index one just the 55 parameter rows of b_1 then kill g0 on Λ³ V. The ray test for the 84 rules
that out. Thus g_3 is nonzero between one-dimensional spaces.

The [comparison back](UNIVERSAL.md) gives an even H-map f:M -> N
nonzero on Tor_3. Only the construction through Tor_3 is needed:
the three invariant obstructions vanish before the additional
parameter arrow is used. Put a=f g, and let c be its scalar on
Tor_3. By the [linear-relation descent](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md)
every such endomorphism acts by a scalar d on N/(J+m)N = Γ₃, J=(Q).
Only the top action is claimed scalar, not the full endomorphism.
Indeed preserving the first exterior relations descends this top
action on Γ₃ to Γ₂ by intertwining every linear multiplication.
The two regular linear forms of the cited source descend it to Γ₀,
and generation in degree one propagates the scalar back up.
If d differs from c, then a - c I
is invertible on the top. It is invertible on N by Nakayama
(J is nilpotent modulo m), and surjective endomorphisms of finite
T modules are injective. But its Tor_3 is zero. Hence d=c, and
a is a unit. The map a^(-1) f is a strict left inverse to g.
This algebraic splitting argument only needs g_3 nonzero, not
rotation equivariance of g once this has been established.

## Checks and limits

[Character check](ray_quotient.rs) expands all 583 weights, compares
with the direct transverse branching, and detects inserting each of
the three physical types one order higher. The fermion check uses
the +1/2 polarization: gamma(l) raises the weight by one, and its
kernel is the upper half by the null Clifford pair. Reversing
that weight admits the other 128 one order later and is detected.
Neither proof needs this fermion check. The [same run](ray_quotient.log)
checks the trace-independent metric and wedge readouts.

An equation target with ray torsion could invalidate division. Extra
vertex types could absorb higher derivatives. A submodule taken
before quotienting, a new parent, or a comparison only up to homotopy
is not tested. This is not simplicity of N, a decision for the
single 117, or a construction of an action. The 256 nonzero-null
waves, 583 ordinary origin classes and 329273 matched defect stay
distinct; no equation normalization changes.
