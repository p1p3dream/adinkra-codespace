# Independent audit of the bounded A330 source-map obstruction

The claim is confined to unrestricted Lorentz four-form parameters and
homogeneous source grades 28 and 30. It is not a curvature-module or
off-shell nonexistence theorem.

The exact exterior character inventory gives one theta28 `00010` copy,
represented by `L wedge Z(A)`. At the same grade, theta30 with one
momentum has only the `00100` contraction `p interior A`; theta32 with
two momenta has no scalar channel. Thus every grade-28 candidate is a
linear combination of these two maps. At the nonnull reference `p=z`,
the transverse `A=v1 wedge v2 wedge v3 wedge v4` has
`p interior A=0`. One exact Fock block of `N_old(L wedge Z(A))`
has 24,128 nonzero cells, including cell 10607 with value -199680.
This single nonzero block suffices to reject **every grade-28
combination with a nonzero q0 coefficient**. It does not exclude a
q1-only constrained map, which is zero on this transverse test and
cannot carry the tested physical four-form channel.

At grade 30, theta30 has one `00010` source and theta32 with one
momentum has no scalar Hom. The same tested input gives a nonzero
`N_old Z(A)` block, again 24,128 cells with cell 10607 equal to
-33280. Hence no nonzero homogeneous grade-30 unrestricted A330 source
map lands in either `C_sigma` branch. Vanishing of `M_+` and `M_-`
on the tested block is immaterial to these exclusions; failure of the
shared `N_old` is enough.

The fixed split-null DVR transfer is also sound at the stated scope.
For `p(s)=v1+s w1`, `p(s)^2=s`, the orthogonal projection of `v1`
is `(v1-s w1)/2`, giving a nonzero transverse `Spin(10)` four-form
component over `Frac(O)`. The transverse `Lambda^4(10)` is an
irreducible 210, while the longitudinal contraction is a distinct
`Lambda^3(10)` 120. Covariance and the nonzero nonnull witness make
the `N_old` map injective on the transverse 210 for every nonnull
momentum after algebraic base change; no longitudinal 120 image can
cancel that component. This is a fraction-field argument, not a
pointwise null-kernel claim. The fixed-frame scalar-isotypic unit from
the separate beta test does not repair raw source membership.

The checked seals are `curvature-fourform-raw-membership-v1/seal.json`
SHA-256 `81900acdc1d8867f35a011b0fa86598c90daf41bea04f8652aa40c8f61bb408a`
and `actual-image-curvature-fourform-grade28-hom-no-go.json`
SHA-256 `0334f5b086b3686ee0eaa9b04f51a3f36791bc6099e2c7e7fe335fb0dc23d9c0`.
The GPU receipt covers one exact output block, not the full operator;
one nonzero block is enough for this negative membership witness.
