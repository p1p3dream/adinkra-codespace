# The two 320-dimensional spaces and a missing spinor channel

September 11, 2026.

## The distinction that matters

Two spaces have the same dimension but are not interchangeable:

1. The Lorentz-irrep vector-spinor with gamma trace zero, dimension 320.
2. The component gravitino potentials modulo `delta psi_a=p_a epsilon`, also
   dimension 320 at nonzero momentum.

At null momentum their relation is not an isomorphism. The intersection of the
gamma-traceless subspace with the gauge image consists of `p_a epsilon` with
slash(p) epsilon=0, a 16-dimensional space. Thus the gamma-traceless Lorentz
representation maps to only 304 dimensions of the 320-dimensional gauge quotient.

This does not weaken FK=0 or invalidate the frozen-target exclusions already
proved. It means that the gamma-traceless target cannot silently be identified
with the full off-shell gauge quotient.

## An explicit annihilator

At the pinned null covector (1,1,0,...,0), use the canonical gauge psi_0=0 and set

```
W(psi) = slash(p) sum_(i=1)^10 Gamma^i psi_i.
```

For any gamma-traceless ambient vector-spinor v, gauge projection gives
`psi_i=v_i-p_i v_0`, so

```
Gamma dot psi = -slash(p) v_0,
W(psi) = -slash(p)^2 v_0 = 0.
```

W has rank 16. The upper bound is rank slash=16, and the device supplies a
three-prime rank-16 lower bound for W D_0, where D_0 is the already certified
diagonal closure defect. Therefore W detects exactly the 16 missing quotient
directions.

## Hook-only correction excluded in the stated class

For auxiliary tensors X in the traceless hooks of dimension 429 and 4290,
consider their zero-derivative Lorentz-equivariant gravitino injections

```
(L_alpha X)_a = Gamma^(b1...bp) e_alpha X_(a;b1...bp),  p=2,5.
```

Their gamma traces vanish: contracting Gamma^a leaves complete antisymmetrization
and vector/form traces, both zero for the hook tensor. These are the unique
such injections into the gamma-traceless vector-spinor, up to scale. Neither
S tensor 429 nor S tensor 4290 contains the spinor-32 summand of the full
vector-spinor.

The device constructs each full hook image using its projector from ambient
`V tensor exterior^p V`. There are 605+5,082 ambient columns; these span the
entire 429+4290 source after projection. The projector removes the complete
antisymmetrization with denominator p+1 and the vector/form trace with
denominator 12-p. A common integer scale 210 is used.

For charge alpha=0, the exact certificate gives

```
W L_0 = 0,
W D_0 != 0,          rank(W D_0)=16.
```

There are 160 nonzero entries in W D_0. Thus no choice of the reverse auxiliary
map M_0 can solve `D_0 + 2 L_0 M_0=0`. This is an exact annihilator witness,
not a conclusion drawn merely from differing modular ranks.

For both tested charges 0 and 16, the hook image has rank 304 at three primes.
Since it lies in ker W, which has dimension 304, these are exact
characteristic-zero ranks and the hook image equals ker W. The augmented image
has rank 320 for charge 0. For charge 16, W D_16=0, so that particular diagonal
defect does lie in the hook image. One charge passing cannot rescue the failure
at charge 0.

This excludes the hook-only repair with unchanged old-to-old laws and these
zero-derivative auxiliary injections. Derivative-dependent injections, different
old laws, and other source/target modules are different classes.

## Why all of the first 1760 descendants still miss this direction

Every bosonic summand of S tensor 1760 has first orthogonal highest-weight
coordinate 2 or 3. None is a pure form. By spinor self-duality, a bosonic irrep X
can couple through `S tensor X -> S` only if X occurs in `S tensor S`.
The latter contains exactly the forms of degrees 0 through 5:

```
S tensor S = 1 + 11 + 55 + 165 + 330 + 462.
```

Consequently none of those first 1760 descendants supplies the missing
spinor-32 part of a zero-derivative gravitino injection. This is a statement
about that derivative level and operator class, not every later descendant.

## A directed extension: retain a spinor-32 auxiliary route

A spinor J in the 32 supplies the form channels above in its first derivative.
This is corpus-motivated: the Gates-Nishino proposal introduces a spinor
superfield whose components provide some auxiliary sectors, without claiming
to finish the full off-shell formulation.
[Gates and Nishino](https://arxiv.org/abs/hep-th/9602011).

The explicit gamma-trace injections from a p-form Y are

```
(L_alpha Y)_a = Gamma_a Gamma^(b1...bp) e_alpha Y_(b1...bp).
```

Their W-images are `11 slash(p) Gamma^(b1...bp) e_alpha`. The device evaluates
all form columns, for p=0,...,5, not a sample. For charge 0 their image ranks are

```
p:       0  1   2   3   4   5
rank:    1  9  16  16  16  16.
```

Thus the two-form is the smallest single form representation in this list that
reaches all 16 missing directions for that charge. This clears only the projected
image obstruction. It does not solve shared M_alpha maps, off-diagonal closure,
the remaining auxiliary blocks, or dynamics. For charge 16 the corresponding
ranks are 0,1,9,15,15,16; its old diagonal defect already has zero W-image.

## Next bounded coupling problem

Do not enlarge the 1760-only tower without adding a route to the spinor trace.
Use the actual defect and Euler maps to solve common Lorentz-equivariant
couplings, including the spinor-32/form channels, rather than independent
fits for each charge. One useful finite organization is S tensor (320+32):
one scalar, two copies of each positive-degree form through degree 5, and the
five traceless hooks of highest weights (2,1^r), r=0,...,4.

Its equivariant endomorphism algebra has dimension `1 + 5*2^2 + 5 = 26`.
This bounds a precisely specified first-order Euler-factor ansatz, not the
universal graded chain-map module at every derivative order. Generator and
relation claims beyond this class still require their own proof.

## Artifacts

Source: `cuda/auxiliary_hook_image_probe.cu`.
Receipt: `results/auxiliary_hook_image_probe_v1/report.json`.
Payload `AUXHOOK2`: four int64 320-by-320 Gram matrices (two injection Grams,
then two augmented Grams), int32 W[32,320], int32 transposed_WD[2,320,32], and
int32 form_W_images[2,1024,32]. Form offsets are 0,1,12,67,232,562,1024.
Charge order is 0,16. All arrays are row-major and little-endian.
