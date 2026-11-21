# Bounded physical convention join for the hook anchor

Reuse the pinned H1760MJ1 basis, inverse, Gamma_upper and charge arrays from
results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin. Its source
snapshot is historical revision6a39a5e5876bad61d7042c1fca56f882dcbe001c.
Do not silently replace it by the previously drifted working-tree recipe.

Let S be the stored Majorana-to-Euclidean spin basis and R=S inverse. The
anchor uses the SAME binary spin basis as the stored Euclidean Pauli model:

    gamma_C(z)=gamma_E(10),
    gamma_C(vi)=-(gamma_E(2i)+i gamma_E(2i+1))/2,
    gamma_C(wi)=-(gamma_E(2i)-i gamma_E(2i+1))/2,

where i=0,...,4 in the last two lines. The symbol i multiplying a gamma is
the imaginary unit. This equality is checked through the stored physical
matrices, not accepted from a name match.

Let W be the11-vector matrix of these Euclidean coefficients, columns ordered
(z,v1,...,v5,w1,...,w5). Define upper-vector M=diag(i,1,...,1)W and
lower-vector L=diag(-i,1,...,1)W. Thus L=eta M, with eta=(-1,1,...,1).
The exact checked identity is

    R gamma_C(A) = sum_a L_(aA) Gamma_physical_upper(a) R.

The inverse spin matrices, inverse vector matrices, pulled-back metric and
charge form are checked. Gaussian integers represent2M,2L,2R,S and M inverse;
all denominators are explicit. No spinor solve or giant exterior transform
is required.

IMPORTANT: M z is physical spatial axis10. It is NOT real timelike axis0.
This fixed inherited convention is retained. No timelike momentum rotation,
Majorana reality condition on Cartan coefficients, or D_lower identification
is introduced silently.

For state-coordinate exterior arrays, X_P=(exterior^12 R) X_C. The factorized
row transport is r_P=r_C(exterior^12 S). Target upper two-forms transform by
exterior^2 M. The two highest target covectors transform by exterior^2(M inverse).
Only these two reduced rows are represented in factorized form. Complete
physical component rows and the SUSY join remain unverified.
