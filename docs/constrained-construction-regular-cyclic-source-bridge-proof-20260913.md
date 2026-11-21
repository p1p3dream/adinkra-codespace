# Exact regular cyclic source bridge

This proof closes the variance and historical-frame interface left open by
the bounded32/source55 audit. It preserves that audit and every earlier v1
file unchanged.

The sealed matrices obey `C^T=-C=C^-1`. For every one of the 55 actual saved
ordinary-theta generators `S`, invariance of charge conjugation gives

    (-S^T)C=CS.

Thus ordinary theta labels carry `S`, derivative labels carry `-S^T`, and
`P=C` is their exact intertwiner. The same calculation for each gamma gives

    (-G(p)^T)C=C G(p).

Consequently the source derivative gamma is `-G(p)^T`. With
`B_source=G(p)C` and `B_formal=C G(p)`, direct multiplication by
`C^T` and `C`, together with `C^2=-I`, gives

    C^T B_source(p) C=B_formal(p).

This congruence is at the same physical momentum. A formal extraction or
operator row transports contravariantly as

    K_source=K_formal C^-1,

and hence `K_source P=K_formal` exactly.

For the historical convention, let `T` satisfy `G(p)^T=G(Tp)`. The gamma
intertwiner rearranges to

    G(p)C=-C G(Tp)=C G(-Tp).

The old exterior code used `C G(p_old)`, so `p_old=-Tp` and its bilinear is
precisely `B_source(p)`. This relation is a coordinate ledger between the old
and source conventions. It does not replace the physical `p` by another ray.
At old `p_old=z`, physical `p=-z`, the included historical `extD` function
agrees entrywise with `partial+B_source theta` on all 16 local factors.

It remains to fix the cyclic sign. Let `alpha` be total parity and let
`H_source` differentiate the source top form by a Weyl exterior symbol.
For a source Clifford element `Y`, the top-form identities give

    Q_theta(a) H_source(Y)=H_source(alpha(Y)d_a),
    D_theta(a) H_source(Y)=H_source(d_a Y).

The isometry `C` extends uniquely to `Lambda(C)`. Substituting
`Y=Lambda(C)alpha(X)` yields

    Q_theta(Ce_i) H_source Lambda(C) alpha(X)
      =H_source Lambda(C)(Xg_i)
      =H_source Lambda(C) alpha(-alpha(X)g_i),

which is the exact saved action `Q_iX=-alpha(X)g_i`. The same substitution in
the `D` identity gives

    D_theta(Ce_i) Psi(X)=-Psi(g_iX).

Every even `F` has an even number of these generator signs, so

    F(D_theta C)Psi=Psi F(g)

with no residual sign. The 16 complementary label pairs are graded tensor
factors. Their checked four-state identities, together with the Koszul tensor
rule, prove the result on the full regular module. Explicitly, for a sorted
formal mask `I`, `k=|I|`, and signed complementary-label map
`C e_i=c_i e_brev(i)`, the image has source theta mask `~brev(I)` and leading
coefficient

    (-1)^(sum(I)+k(k+1)/2) product(i in I,c_i).

The pair-factor top ordering `(0,31,1,30,...,15,16)` differs from global
`(0,1,...,31)` ordering by 240 inversions. Its parity is even, so there is no
additional global top-form sign.

Equivalently, for an increasing formal mask `I` of degree `k`, the global
coordinate formula is

    theta mask = complement(reverse32(I)),
    coefficient sign = (-1)^(sum(I)+k(k+1)/2) product_(i in I) c_i.

Here `reverse32(i)=31-i`. The sign includes the even orientation of the 240
inversions needed to put the 16 reversed complementary label pairs into the
global pair-top order. Thus the local factor identities and this global
Koszul orientation fix the full 32-label sign, rather than assuming it.

The receipt is deliberately small: it checks only the complete 32-label,
55-generator, 11-vector matrix identities and the 16 local cyclic factors.
It does not repeat an exterior basis expansion, change any earlier physical
source, prove a new constraint solution, or assert off-shell irreducibility.

## Versioned correction of the saved theta28 witness

The old theta28 payload and seal are retained byte for byte. Its selected
formal derivative word is `I={1,6,7,16}`. The former literal-theta reading
applied `H_source alpha` without the required `Lambda(C)` and reported the
complement of `I`, mask `4294901565`, with coefficient `-1/6144`.

The exact bridge sends the derivative set to

    C(I)={15,24,25,30}.

The exterior coefficient of `Lambda(C)` on this ordered degree-four word is
`-1`; both old and new top-form differentiation signs are `+1`, and `alpha`
is `+1` in degree four. Therefore the corrected literal source coordinate is

    theta mask 3170861055, coefficient +1/6144.

This theta monomial has 15 lower-half and 13 upper-half labels, so its null
boost is `+1`. It no longer supports the old negative-boost locality claim.
This is an interpretation receipt for the existing formal coefficient, not a
rerun or mutation of its sealed numerical producer.
