# Free gauge parameters for the radical-pair scalar source

September 13, 2026. Analytic transfer of existing exact constructions.
No new GPU run or independently reviewed theorem is claimed here.

## Result and boundary

The completed on-shell scalar comparison can be presented with an
image-constrained scalar source `J^2` and an explicit finite family of
unconstrained gauge parameters over the supersymmetry algebra A.
Here free/unconstrained means free over the ON-SHELL algebra A over
`k[p]/(p^2)`. Every parameter is already annihilated by p^2. These are not
unrestricted ordinary spacetime superfield parameters over k[p], and this
does not remove the off-shell gauge-parameter obstruction.
The construction below gives 124,422 redundant factored gauge generators.
It requires no momentum denominator and no saturation equation on those
gauge parameters. This is a first presentation, not a finite free resolution.

The physical quotient is exactly the already known polynomial module:

```
J^2 / im K_pair = Pbar = C / ker F_C.
```

This improves a scalar-source presentation. It does not discover a new
physical carrier, remove the mass-shell equation, supply auxiliary fields,
or establish off-shell irreducibility. The source is an actual submodule of
ordinary scalar U, not a claim that the redundant parameter superfields are
themselves one scalar superfield. The image constraint `U in J^2` is not
silently identified with the previously used differential constraint
`U in C=Ann(J^15)` at the affine origin.

## 1. Existing ingredients, with their exact normalizations

Work over `R=k[p]/(p^2)` in characteristic zero. Let A be the polynomial
supersymmetry Clifford algebra and U its cyclic regular scalar module.
Set `N=slash(p)`, `D_i=Q_source(N e_i)` and `d_ij=D_i D_j` for `i<j`.
The 496 elements d_ij generate J^2 as a left A-module.

Use the already completed physical parameter module

```
H = W_G + W_F + W_R,  dimensions (330,1408,1144),
L : R tensor H -> Pbar,
K : R tensor (V tensor H) -> R tensor H,
ker L = im K.
```

K is the explicit Cartan formula, with 31,702 redundant columns. Its
minimal relation dimension is 11,309, but no minimal relation matrix is
needed here. Use the four already proved blocks Qhat_alpha on H with
`L Qhat_alpha = Q_curvature,alpha L`. Qhat need not close strictly on H.

For ordered four-form indices I define the established constant tensors

```
B_(I;ij) = (C Gamma_lowerI)_(ij),
Z_(I;ij) = (Gamma_upperI C^(-1))_(ij),
sum_(i<j) B_(J;ij) Z_(I;ij) = -16 delta_JI.
```

The notation B here is a four-form bilinear, not the translation matrix.
Define a constant map `h : k^496 -> W_G` by `h(e_ij)_I=2 B_(I;ij)`.
The global polynomial seed identity proves

```
F_C(d_ij) = L_G(h(e_ij)).
```

The factor two is essential: L_G is `epsilon iota`, whereas the radical
seed is `2 epsilon iota B`.

## 2. An explicit R-linear lift s of all physical parameters

First set

```
s_G(A) = -(1/32) sum_(I,i<j) Z_(I;ij) A_I d_ij.
```

Then `F_C s_G=L_G`. For the first descendant let E be the already bound
six-term gamma exterior map with `Phi E=-315 Pi_2`. Since the actual
G-to-F parameter transformation is Phi/30, its right inverse is

```
t_F = -2 E/21 : W_F -> S_charge tensor W_G.
```

Writing `t_F(Y)=sum_alpha e_alpha tensor A_alpha(Y)`, define

```
s_F(Y) = sum_alpha Q_source,alpha s_G(A_alpha(Y)).
```

It has only the physical fermion curvature image, and `F_C s_F=L_F`.
Do not use -E/21 here: that is the right inverse for the older Phi/15
seed normalization.

For the second descendant use the previously defined charge-indexed map
`Ycal(W)` satisfying `Omega(Ycal(W))=-192 W`. Since the F-to-W parameter
transformation is -Omega/3, define `t_W=Ycal/64`. Write its components as
`Y_alpha(W)` and form the known linear-momentum four-form parameter

```
a_W(W) = sum_alpha Qhat_(G<-F),alpha Y_alpha(W).
s_W(W) = sum_alpha Q_source,alpha s_F(Y_alpha(W)) - s_G(a_W(W)).
```

The subtraction removes the unwanted four-form curvature, so
`F_C s_W=L_R`. Extend `s=s_G+s_F+s_W` R-linearly to R tensor H.
All three formulas lie in J^2, use finite words and constant rational
denominators, and satisfy `F_C s=L`. They are not asserted A-linear.

In particular these formulas prove `F_C(J^2)=Pbar`, since L is globally
surjective. The full saturated source C is therefore unnecessary for this
particular physical quotient, even at the level of polynomial modules.

## 3. Three explicit finite gauge-generator families

For each pair i<j, charge alpha, basis element v of H, and vector label j,
take the following elements of J^2:

```
g_pair,ij = d_ij - s_G(h(e_ij)),
g_action,alpha,v = Q_source,alpha s(v) - s(Qhat_alpha v),
g_relation,j,v = s(K_j v).
```

Extend their assignment A-linearly from free parameter copies of A. This
is K_pair. Counts are 496, 32*2882=92,224 and 11*2882=31,702, totaling
124,422. Constant tensor symmetries in H specify vector spaces, not
momentum-dependent differential conditions on gauge parameters.

Every generator has zero F_C image, by the seed identity, intertwining,
or strict LK=0 respectively. Thus the entire A-span is gauge. In
particular the image is preserved by every supercharge, without weakening
strict gauge invariance or requiring Qhat to close on its free parameters.

The first family has the particularly explicit numerator

```
16 g_pair,ij = 16 d_ij + sum_(I,k<l) Z_(I;kl) B_(I;ij) d_kl.
```

Its pair-label projector is `I+Z^T B/16`, of constant rank 166. This does
not assert that its scalar-image rank is 166 on every momentum fibre.
Keeping all 496 columns avoids choosing an unexported constant basis.

## 4. Completeness proof, without a regularity guess

Let G_new be the A-span of the three families and W=J^2/G_new.
The map s induces an R-linear map `R tensor H -> W`.

Every d_ij equals s(h(e_ij)) in W by the pair relations. Every Q_alpha
times s(v) equals s(Qhat_alpha v) there by the action relations. Applying
these relations successively reduces each finite ordered Q word times
a source generator to s of a polynomial H parameter. Central momentum
coefficients commute through this reduction. Thus s is surjective onto W.
No extrapolation from finitely many tested word lengths is involved.

The relation family makes s vanish on im K. Exactness of the existing
physical presentation therefore gives a surjection

```
s_bar : Pbar=(R tensor H)/im K -> W.
```

Conversely F_C kills G_new, so it descends to `f_bar:W -> Pbar`.
The identity F_C s=L proves `f_bar s_bar=I_Pbar`. Since s_bar is also
surjective, it is an isomorphism with inverse f_bar. Consequently

```
G_new = J^2 intersect ker F_C.
```

This proves the complete first gauge image for J^2, not just containment
or equality away from the origin. No free resolution of J^2 is presumed.

## 5. Relation to the saturated scalar source

Surjectivity of both comparisons proves

```
C = J^2 + ker F_C,
(ker F_C)/(J^2 intersect ker F_C) = C/J^2.
```

Using the existing saturation-bound premise, the latter quotient is
supported at the vertex and is annihilated by m^152. It is not asserted
zero. Thus transferring
the new free gauge family back to all of C would still miss that vertex
quotient unless additional generators were supplied. Choosing J^2 as
the source avoids this issue while leaving Pbar unchanged.

## 6. Evidence dependencies and next executable check

This transfer uses the exact existing statements in:

- `adynkra-11d-fourform-polynomial-presentation-20260912.md`, section 5;
- `adynkra-11d-polynomial-gravitino-descendant-20260912.md`, section 2;
- `adynkra-11d-polynomial-graviton-descendant-20260912.md`, section 3;
- `adynkra-11d-physical-polynomial-generation-20260912.md`;
- `adynkra-11d-physical-cartan-gauge-presentation-20260912.md`;
- `adynkra-11d-physical-parameter-supersymmetry-20260912.md`;
- `adynkra-11d-scalar-curvature-descent-proof-20260912.md`.

The new operation is presentation transfer, not a missing gamma identity.
A defensible next executable gate would export this exact three-family
factored circuit, bind the listed input certificates, and independently
replay the -2/21 and 1/64 normalization joins plus selected source-level
generator expansions. Such a replay validates the implementation, not
the completeness proof. It must not be advertised as newly discovering
the already certified physical maps or as progress to off-shell closure.

No new GPU kernel is necessary to establish the algebraic transfer above.
Avoid burning a run on known 330/627 or higher-action identities. The
genuinely different construction question remains an off-shell source and
auxiliary/gauge complex over k[p], or another precisely specified notion
of reduction beyond this known on-shell physical quotient.
