# Finite four-form seed and explicit mass-shell nullhomotopy

September 12, 2026. This supplies the finite polynomial-ring seed behind
the already constructed four-form mass-shell resolution. Together with
the fermion and Weyl results, all three physical sectors now have explicit
finite T-free resolutions. Their targets remain on shell.

## 1. The finite seed

Let T=k[p_0,...,p_10], q=p^2, R=T/(q), epsilon=p wedge and
iota=i_(p sharp). The four-form target is M_G=im(epsilon iota) over R.
Set

```
V_0=Lambda^4 V,
V_i=Lambda^(4-i) V + Lambda^(4+i) V, 1<=i<=4,
V_5=Lambda^9 V, V_6=Lambda^10 V, V_7=Lambda^11 V.
```

An exterior power outside degrees zero through eleven is omitted.
The augmentation and differentials are

```
T(-2) tensor V_0 -> M_G: epsilon iota modulo q,
d_1(A_3,A_5)=epsilon A_3+iota A_5,
d_i=epsilon on the lower-form branch, iota on the upper branch, i>=2.
```

The free term in homological degree i is T(-2-i) tensor V_i. Its ranks are

```
330,627,517,341,166,55,11,1.
```

These agree with the independently obtained complete T-Betti numbers.

## 2. Direct proof of exactness over T

At V_0, the earlier complete four-form presentation over R says that the
kernel of the augmentation is generated modulo q by epsilon Lambda^3
and iota Lambda^5. Lifting to T only adds multiples q Z. But

```
q Z=epsilon iota Z+iota epsilon Z
```

already lies in im d_1. Thus the augmentation kernel over T is exactly
im d_1, not just equal away from q=0.

Suppose epsilon A_3+iota A_5=0 over T. Applying iota and the anticommutator
identity gives q epsilon A_3=0. Since T is a domain and the form modules
are free, epsilon A_3=0 and then iota A_5=0 separately. Koszul exactness
for the eleven polynomial variables gives

```
A_3=epsilon A_2, A_5=iota A_6.
```

The rest of the displayed complex consists of these two Koszul tails.
They are exact, with injective terminal maps from Lambda^0 on the lower
branch and Lambda^11 on the upper branch. This proves finite exactness
directly, without relying on a sequence of numerical ranks or on the
regularity theorem. The linear entries make the resolution minimal.

## 3. A complete square-zero q-nullhomotopy

Define h_i:V_i -> V_(i+1) with polynomial degree one by

```
h_0(Z)=(iota Z,epsilon Z),
h_i=iota on the lower branch and epsilon on the upper branch, i>=1.
```

The terminal or absent branch maps are zero. Then, over T,

```
d^2=0,
d h+h d=q I,
h^2=0.
```

Within either branch these are the elementary identities epsilon squared
and iota squared equal to zero, and epsilon iota+iota epsilon=q. At the
meeting term V_0, h_0 supplies both parts of that anticommutator. The
off-diagonal compositions at V_1 vanish by epsilon squared or iota
squared. The boundary terms use the same identities, with the exterior
operator at degree eleven or contraction at degree zero equal to zero.

Consequently one explicit first nullhomotopy suffices. There are no
nonzero higher q-homotopies needed for this seed.

## 4. Exact join to the previously exported infinite resolution

The associated R-free complex has homological terms

```
G_i = direct_sum_(j>=0) (T(-2-i+2j) tensor V_(i-2j) tensor_T R)(-2j).
```

Thus every summand has shift -2-i. The differential is d within a fixed
divided-power index and h while lowering that index by one. The identities
in section 3 make its square zero modulo q.

For a form degree r, its unique finite seed position is k=|r-4|. It appears
in G_i exactly when k<=i and i-k is even. Therefore G_i is precisely the
earlier space B_i of all r-forms satisfying |r-4|<=i and the required
parity. The inward contribution is d_k; the outward contribution is h_k
when the divided-power index is positive. Their sum is the projected
operator epsilon+iota from the complete four-form resolution.

The GPU compares every coefficient of this assembly through both full
periodic tail maps with the existing `G4GAUGE1` payload. This is an exact
join of actual signed coefficient matrices, not a comparison of Betti
numbers. Since the joined infinite complex was already proved exact,
this also checks the mass-shell construction independently of invoking
a general resolution-construction theorem.

## 5. What is now finite and explicit across the physical module

The three sector constructions provide finite T-free resolutions:

| Sector | Length | Minimum parameter degree | Differential description |
| --- | ---: | ---: | --- |
| G | 7 | 2 | two inward Koszul tails |
| F | 9 | 3 | two modified gamma-projector steps, then Koszul contraction |
| W | 9 | 4 | modified Young/trace steps, then Young-projected contraction |

The companion proofs are
`adynkra-11d-fermion-finite-gauge-resolution-20260912.md` and
`adynkra-11d-weyl-finite-gauge-resolution-20260912.md`.
The direct sum is a finite free resolution of the complete physical
section module M_G+M_F+M_W over T. It is still annihilated by q at
homological degree zero.

The four-form q-nullhomotopy is now explicit. The corresponding fermion
and Weyl q-nullhomotopies, and a compatible supersymmetry action on the
full higher complexes, are not supplied by this result. Polynomial-ring
resolution is not a change of the on-shell target into off-shell fields.

## 6. Device certificate

`fourform_finite_seed_homotopy.cu` exports both d and h as signed sparse
momentum-coefficient maps in eleven-bit exterior bases. It checks:

* 72,006 coefficients of d squared;
* 135,168 coefficients of h squared;
* 135,168 coefficients of d h+h d=q I;
* 225,280 coefficients joining the assembled complex to `G4GAUGE1`;
* 2,048 nonzero residuals against a deliberately wrong sign for the
  time-square coefficient of q.

Every unordered quadratic monomial includes both ordered contributions
when its axes differ. The potential output mask is fixed by the source
and those axes, so no other output rows can be missed. All numerical
construction and arithmetic run on the GPU.

The new `G4SEEDH1` payload stores statistics, the eight finite basis-index
arrays, and all coefficient entries of d and h. Source types determine
the layout. The runner binds the incoming 67-suite index and the earlier
full-resolution payload, with full memcheck, synccheck and identical
ordinary replays. This remains an on-shell physical-module result, not
an off-shell irreducibility theorem.
