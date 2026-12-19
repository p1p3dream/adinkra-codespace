# Bounded32-label charge dual and momentum-frame audit

This gate does not modify old seals or declare a corrected source lift.
The canonical SQPGATE1 matrices define C_(a,31-a)=c_a and
Z=G_z=diag((-1)^popcount(a)). Write B(p)=C G(p).

Export the actual32x32 matrices C,Z,M=CZ=B(z) and vector changes

    A:z -> -z, v_i -> -w_i, w_i -> -v_i,
    K:z -> -z, v_i -> v_i, w_i -> w_i,
    V:z -> z, v_i -> -w_i, w_i -> -v_i.

Check all55 bivector Lie generators:

    L^T C+C L=0,
    Z L_ab Z=H_a H_b L_ab, H_z=1,H_other=-1,
    M L M=-(Z L Z)^T.

Check all11 vector metric joins:

    C B(p) C^T=B(Ap),
    Z B(p) Z^T=B(Kp),
    M B(p) M^T=B(Vp).

M is the reference-z inverse metric and preserves B(z), but, like C,
sends the null metric at v1 to that at-w1.

C is an intertwiner between dual spinor coefficient actions, but its metric
join requires a base-vector change. It swaps the declared null ray v1 to-w1.
Therefore it is NOT an allowed fixed-p correction by itself. Export the
fixed-p residual counts, including the nonzero null-ray failure. Z preserves
B(v1+s w1) but reverses B(z); do not conflate these two maps.

## Exact historical raw-code composite

The historical repairpbw::duality uses target ~bitreverse(m), coefficient
product_(i in m) c_i*(-1)^(31-i). The following theta_map reverses that mask
again and multiplies every selected metric_z(i)=-c_i*(-1)^popcount(i).
Since the total product of the32 metric signs is1, the combined output is
~m with coefficient (-1)^(sum i + sum popcount(i)).

Plain H_top alpha has coefficient (-1)^(sum i+degree(m)). Their relative
label factor is exterior(-Z), hence exterior Z on even input degrees.
Verify these exact raw-code identities on all singletons and pairs, all33
initial degree masks and a fixed1024-mask family. The identity for all masks
then follows from the displayed multiplicative sign characters.

Do not infer that raw theta_map is the complete all-degree exterior-linear
map: reversing a sorted k-tuple under the literal inverse-B label map also
has sorting sign (-1)^(k(k-1)/2). This is+ for degree16 and0mod4 but- for
historical degree22. An arbitrary correction-column normalization could
absorb that sign, whereas an absolute field normalization cannot.

## Remaining interface

The historical nonnull theta-to-regular-Clifford bridge uses B(p)^-1 and is
momentum-dependent, not the constant C map. At a null divisor B^-1 is
singular. The integral top-form interface and that nonnull regular interface
must be compared with the Clifford-volume/parity factor before transporting
literal source degrees or physical momentum labels. This audit proves the
listed32-label identities and rejects the naive fixed-p C join; it does not
silently certify the missing complete ordinary-source/PBW composite.

Scientific arithmetic is exact GPU integer arithmetic. Input gamma entries
have absolute value<=1; a bivector entry is a sum of64 unit products. The
monomial C and Z joins and metric joins are far below signed64. No exterior
array expansion is used. Independent fixed-p failures are retained as controls.

## Complete exterior sign bookkeeping

Fix T_top(e_I)=partial_I Theta_top with I increasing and derivatives written
in that same increasing order. At n=|I|, k=32-n, the raw historical duality is
(-1)^(n(n-1)/2) T_top exterior^n(C^T). Raw theta_map is
(-1)^(k(k-1)/2) exterior^k(M), with M=B(z), det M=1.
Since M C^T=-Z, the genuine exterior composition is
T_top exterior^n(-Z). The two omitted sorting phases multiply to(-1)^n,
so the actual raw composition is T_top exterior^n(Z). This agrees with the
explicit sign-character test above at odd as well as even degree. Neither
raw-map omission may be dropped when absolute field normalization matters.

## Actual saved source replacement action, included before execution

Generate all55 source matrices from the exact saved bit operations:5 diagonal
Cartans spin_weight;10 short roots short_action with lower-bit Jordan signs;
20 positive long roots long_steps and their20 transposes. These are not
assumed to equal a named gamma convention. Verify every matrix entry against

    E_a=-G_va Z, F_a=G_wa Z, H_a=[G_va,G_wa],
    E_(a-b)=-G_va G_wb, E_(a+b)=-G_va G_vb,

and the transposed negative long roots. Export all55 actual source matrices.
Compute every commutator with every11 gamma, project onto the vector gamma
span and verify every resulting entry. Export all55 vector actions V_L.
The complete metric Ward identity is

    L^T B(p)+B(p)L=-B(V_L p).

Also export all55 matrices induced by the historical top composite,
F_hist=-Z L^T Z=M L M. Compare them with the direct formal gamma action of
the SAME named vector generator. Nonzero differences are retained, not
renamed as a successful source bridge. This determines which action the
historical composite actually induces and leaves any remaining physical
momentum/regular-module identification explicit.

The source identities follow the already saved short_action, long_steps and
spin_root_join circuits in momentum_quartic_scalar_seed_v1.cu and
scalar_constraint_weight_basis.cuh. The additional check cost is55*1024
source entries and619520 entries each for vector covariance and metric Ward.
The source and gamma entries are bounded by1; commutators have bound64.
