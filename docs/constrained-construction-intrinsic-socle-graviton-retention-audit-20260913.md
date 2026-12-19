# Existing transverse graviton lift versus the intrinsic image fiber

Read-only audit. No new GPU calculation.

## Bound existing map

The actual saved map is

    J_sigma(h)=U_sigma(STF h)+(21/11)tr(h)V_sigma,
    U_sigma(T)=iota(T) +/- (5120/13)T(p,p)
               [Omega20+2sOmega24+3s²Omega28+4s³Omega32].

See the smaller-global-graviton-lift proof and trace-inclusive-current-source-lift proof. The trace lift seal is b580eebfe3a406cfe52abf0c385fe5aedde44eaabbc4db4708a7a3b134e85fd6. The single primitive65 embedding is fixed by iota(v1²)=h0, with dual normalization seal695ba6f9dabb7ca78dddc5161529b17ee689336f1e320d82a318449641719dc8.

For the transverse44 of the null-frame Spin9, tr(h)=T(p(s),p(s))=0. Thus throughout the fixed deformation J_sigma(h)=iota(h), without any trace or higher-theta correction.

## Pointwise null product is zero

The sealed null-symbol theorem gives

    Fhat(0)=constant * r_top N(t),

where all16 r generators are radical and N(t) is an invertible active-Clifford matrix. Seal486047b63bea4ff2794c77f267ee59157192df4e94ca87e853fb8b83e53defe6 explicitly binds radical labels0..15 and active labels16..31 to the actual gamma payload.

The source weight convention is explicit in cuda/scalar_constraint_weight_basis.cuh: first16 spinor variables have first doubled weight+1 and last16 have-1. Every transverse graviton has first Cartan weight0. Since iota is an equivariant theta16 map, each of its transverse monomials has exactly8 variables from each half. This is a representation-weight consequence, not a sampled support count. The saved descendant payload is fe4f50543115ff9ff8ae10903c6411c06cf5bb7a6aa44141b4969b4bcc9ac6d9, with validationf0e05f4357c39529b49084103beb10b4a6a1625df3f09f02da058165fdc7c63b.

At null momentum the radical D generators are pure independent derivatives in the corresponding dual theta plane. The constant charge-conjugation convention may exchange the two halves, but both occupancies are8. Active D generators do not create variables in that radical-dual plane because the cross bilinear block is zero. Differentiating in all16 radical directions therefore kills the entire transverse image:

    Fhat(0) J_sigma(h44)=0.

No new pointwise multiplication job is needed. The older generic nonzero h0-image receipt does not contradict this: it is at nonnull momentum, and h0=v1² is not itself the transverse highest vector for null p=v1.

## Stronger fixed-lift parity issue

In the fixed deformation, let P_R be parity of the radical-dual theta count. The transverse map has P_R=+1. Fhat and active Q preserve P_R, as their radical factors occur in even number and active Q changes no radical coordinate.

The regular-module identification generated from top theta preserves this parity: top radical degree16 is even, radical D changes that parity once, and active D preserves it. Hence P_R matches the previously certified PBW (-1)^N. This parity join is independently reviewed; it must not be replaced by a nonnull field-quantization matrix whose inverse degenerates at null.

The intrinsic scalar image generator has only odd N degrees3,5,7,9,11,13, so it has P_R=-1. Active Q generates its whole physical S without changing P_R. Consequently the unchanged intrinsic class of Fhat J_sigma(h44), if nonzero, cannot lie in that S. Its intersection with S is zero by the two parity eigenspaces. Pointwise vanishing alone would not prove this stronger statement.

This is an obstruction to retaining the existing transverse lift unchanged, not to a corrected source map, not to the abstract physical-type submodule, and not a claim about equality of the FULL-U and constrained-source image lattices.

## Smallest remaining actual-field join

After the independent parity join is accepted, another pointwise null rank test would add nothing. The new intrinsic S already has the exact scalar preimage b with basis[6,7,10,11,12,13]=(288,-144,-48,8,48,-8). The smallest genuinely new field construction is to take ONE bound physical transverse graviton vector in the active256 module, tensor it with b under the fixed Morita inverse, and recover its ordinary-theta preimage or a precise factored circuit. Its comparison with iota(h) must include theta grading, momentum degree, and any null-frame denominators.

That construction would be a new local-frame physical-field representative. It would still require a global Lorentz/locality join, gauge relations, extension to84/128, and a proof of membership in the selected constrained source. Inventory labels and the existence of abstract S do not supply those maps. No such inverse-Morita field circuit or GPU launch is asserted in this note.
