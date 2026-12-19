# Ordered-product audit and the torsion alternative

## A. Contract

Audit of the [matched Ward test](../../p05_117_kinetic_test_20261209/README.md).
Use the gauge quotient, characteristic zero, the graded linear dual
at opposite momentum, and the even arrow after equation suspension.
Work on the smooth nonzero-null normal trait, not the vertex. The
field and equation fibres are the selected ones. There is also an
application to arbitrary finite strict quotients below. This is a
linear action test, not a requirement on all systems of equations.

## B. Trace and proof

The [punctured comparison](../../p05_full32_standalone_117_punctured_null_review-20261208.md)
gives 256 simple δ factors and 73,400,064 units. The normal quotient
is not the vertex defect. [Sheet review](SHEETS117.md) checks the
marked column and the descent step, not a new computation of the
ordinary Smith form. The [swap](../../p05_117_kinetic_test_20261209/dual/ordered-swap-audit.md)
fixes the normal trait, and reversal carries both chosen radical
label lines to themselves up to nonzero scalars. Only the rank at
δ=0 is compared across signs. The compact swap interchanges the
two labels with product of multipliers one. They are the literal
0,15 pair, not arbitrary conjugates on the generic fibre.

Write a²=b²=0, ab+ba=κδ, κ=±2; J=ab here is an ordered product,
not the parity volume. The remaining active 16 labels commute with
J by the zero mixed brackets. At δ=0 a simple active module has
dimension 256. A radical label on it, multiplied by active chirality,
commutes with the matrix algebra, so is scalar; its square is zero
and it vanishes.

For a square equivariant map D:F -> S of free trait modules with a
single simple crossing write P=ker D₀, C=coker D₀, U=im D₀. The
first normal β:P -> C, x ↦ [Dj/δ] for j lifting x, is invertible.
Both P and C are killed by a,b. On H=ker J₀/im J₀ define

    L[x]=[Jj/δ mod δ].

Changing a lift adds a boundary, and for a lifted boundary Jz one
gets κJz by J²=κδJ. The same identity yields L²=κL. Compact swap
takes L to κ-L. Define

    m=dim(P intersect J₀F₀),    d=rank(C -> J₀S₀/J₀U).

Both are 0 or 256 by active simplicity. For x in P put Jj=δf
and Dj=δs. Then Df=Js by cancellation. Thus J₀s₀ is in J₀U
exactly when f₀ lies in P+J₀F₀. Since β is onto, d=0 exactly
when L preserves the image of P in H. If m=256, this image is
zero, so d=0. If m=d=0 the image is simple and L is scalar there.
The scalar would obey λ²=κλ and 2λ=κ, impossible.
Finally rank(J₀|U)=rank(J₀|F₀)-m, hence the rank difference S
minus F is d-m=±256. The sign is **not** transferred from any
ambient calculation.

Duality reverses ab up to signs and ba=-ab on the special fibre.
Opposite transport therefore gives the field rank again on the
opposite field dual. For any regular Ward comparison Φ:S₊ -> F₋*
of special corank c, the ranks on both ends lie between the rank
on its image and that rank plus c, by restriction and quotient.
Thus c>=256, and ord det(ΦD)>=512 when generically invertible.
This is not a claim of sharpness. If Ward holds only for K=ΦD,
regular Φ is Ward by generic cancellation and torsion-freeness.

For reciprocal K, restriction to P₋ kills Φ₀U₊, so the normal
pairing is β followed by the induced C₊ -> P₋*. This is immediate
by evaluating K(j,l)/δ on lifts. If nonzero, the induced map is an
isomorphism by active simplicity, so ker Φ₀ lies in U₊. The nullity
of K₀ is 256 + dim(ker Φ₀ intersect U₊), at least 512 in this case.
If nullity is exactly 256, projection of ker Φ₀ into C₊ is injective,
hence onto by the corank bound. The induced form is zero. This
verifies the [two implications](../../p05_117_kinetic_test_20261209/dual/physical-dichotomy-audit.md)
without asserting existence at either minimum.

The [weak generic form](../../p05_117_kinetic_test_20261209/generic/README.md)
does not contradict this. In the transported frame the odd operator
transpose is twisted by the label involution; diagonal oscillator
weights 1,i solve a=-ib, b=ia for one parity (change i to -i for
the other). The reflection and D5 duality both exchange sheets,
so twisted pairing is within each sheet. The product of four spatial
axes implementing the longest element has square +1 and commutes
with the fifth-plane reversal. Invariance pairs a highest vector
nontrivially with its translate and gives transpose sign +1.
The linear solution space descends and the determinant polynomial
is not identically zero. Clearing finitely many invariant divisors
preserves the identities, not the first normal. This checks the
logic, not a numerical pole order for the selected form.

### No torsion escape for a nonzero normal

This application does **not** require a regular comparison Φ or
any fixed equation module. Suppose a finite covariant model has a
regular reciprocal scalar bilinear kinetic on fields modulo gauge,
with strict charge Ward identities and exactly one 256-dimensional
null kernel at each sign, with nonzero ordinary first normal.
Assume the same ordinary supertranslation algebra and Spin transport.
Specialize the actual gauge cokernel to the normal DVR. This uses
right exactness, not flatness of the original presentation.

Torsion in either field module pairs to zero with every vector,
since scalar values lie in a domain. Over the DVR the torsion
submodule is a direct summand as a bare module. Any nonzero such
summand gives a nonzero subspace of the specialized kernel.
It is active-stable, hence is the entire simple kernel; taking
torsion lifts would make the first normal identically zero.
Changing the lifts by δ multiples cannot affect this pairing by
reciprocity. Thus **both trait fields must be free**. No assertion
of freeness at zero is involved.

Now apply the ordered argument directly with D=K and S the opposite
field dual. The nonzero normal is an isomorphism between simple
modules, so splitting off a unit block gives a residual matrix
δ times a unit, justifying the single simple crossing premise.
The compact and opposite operations are actual Spin transformations
of **charge labels**, and act on every such covariant module.
The rank difference must be ±256 and must simultaneously be zero.
This contradicts the kinetic contract even with a singular vertex,
nonfree equation object or gauge torsion. It is consistent with the
[flat gauge obstruction](../../../../physical-fk-full32-flat-gauge-even-simple-gate-20261129.md).
A cross pairing with a different module, a degenerate first normal,
a nonregular kinetic, or a prescription other than the actual
specialized gauge cokernel is not covered by this argument.

## C. Executed checks

All 24 entries of the kinetic PACKAGE.sha256 and all three entries
of dual/ORDERED-SWAP-SHA256SUMS matched. Recompiled dual/swap-check.rs
with Rust 2021, optimization and overflow checks, ran on the archived
gamma file results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
(SHA-256 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b).
Output matched swap-check.txt byte for byte: antibracket 1 in the
normalized slash pair, reversal multipliers i(1,1), compact exchange
both +1. The [reader](sheet117/check.log) enumerated both possible
(m,d) for both κ. This is a label and algebra check, not a fresh
physical probe, an identification of the realized sign or a replay
of the full ordinary complex.
