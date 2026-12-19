# Primitive Weyl quartic source: frozen bounded gate

This is a source embedding prerequisite, not an intrinsic-image retention result.
The existing null curvature extraction libraries do not supply this embedding.

## Input and variance

Use only the sealed SQPGATE1 canonical gamma matrices. Vector basis is
z,v1,...,v5,w1,...,w5 with g(z,z)=1 and g(vi,wj)=delta_ij/2.
The covariant D generators carry the dual spinor representation. Their
coefficient bivector is C Gamma_[abc], not Gamma_[abc] C^-1.
Here C_(r,31-r)=(-1)^popcount(r&21), C^2=-1.
Indeed C Gamma(gv)=g^-T(C Gamma(v))g^-1, with the corresponding higher
antisymmetric products. This binds covariance without a new highest-weight solve.
No physical charge coefficient is substituted for a D coordinate.

Take k=v1, u=v2, h=u tensor u. Both vectors are null and orthogonal, so
W=(k wedge u) tensor (k wedge u) is a nonzero tracefree algebraic Weyl
curvature of a transverse complex graviton. This fixes normalization by

    K_e = (1/2) D^T C Gamma_[k u e] D,
    j4(W) = sum_e g^(e,dual(e)) K_e wedge K_dual(e).

The sum is over all 11 vector coordinates: dual(0)=0, dual(i)=i+5 for
1<=i<=5, dual(i)=i-5 otherwise; inverse metric weight is1 for z and2
otherwise. This direct formula fixes the two antisymmetric-pair factors;
it is not silently equated to an unrestricted four-index contraction.

For this pair k,u, the normalized antisymmetric gamma is

    Gamma_[k u e] = Gk Gu Ge - g(u,e) Gk + g(k,e) Gu.

The producer stores twice each bivector, B_e=2 C Gamma_[k u e], and the
quartic numerator consequently represents 4*j4. All 35960 sorted quartic
coefficients use the six wedge shuffles, with signs +,-,+,+,-,+.
An independent full24 permutation replay must equal four times that numerator.
The twice-gamma formula is checked independently against all six gamma
permutations: their signed sum equals three times B after multiplication by C.

## Acceptance

1. Bound all11264 input gamma entries by1 before products.
2. Check all11264 bivector antisymmetry entries and all11264 gamma3 replays.
3. Export every quartic coefficient, not just the active sector.
4. Require nonzero j4 and zero support outside active indices16..31.
5. Check every496 output of the complete invariant contraction
   Lambda=sum_(r=0)^15 c_r i_(31-r) i_r, including independent fixed
   contraction controls. For input D0 D1 D30 D31 the complete contraction is
   +D1 D30-D0 D31, with every other output zero. No support sampling.
6. Independently replay all35960 coefficients and reject a sign mutation.

Zero j4 with otherwise correct implementation is a bounded Fierz negative,
not a proof that the unique1144 embedding does not exist. Nonzero j4 plus
covariance gives an injection of the irreducible Weyl1144. The inventory of
Lambda² has only1,165,330, so its Lambda contraction is identically zero;
the numerical complete contraction is an independent control of the formula.

## Next source, not yet tested

Let L=sum_r c_r D_r wedge D_(31-r). Form j10=(L³/3!) wedge j4 and map
by the already bound Phi=H alpha to literal theta22. Primitivity and the
symplectic Lefschetz identity imply this is nonzero; the unique02000 at
Lambda10 fixes the copy. At the chosen null ray it has exactly r3 a7 and
therefore the correct boost+2 for a momentum-degree2 Weyl metric lift.
L is exterior multiplication, not the differential operator q cubed.

The next required test is the correctly normalized UNIT scalar Morita
projection at N=3. A nonzero raw source coefficient does not establish it.
A passing unit projection proves retention inside the Lorentz/Q-generated
image submodule, not that the entire raw F image already lies in physical S.
The full source has a kernel; this is not a strict null-SUSY source section.

## Arithmetic

GPU integer arithmetic only. Gamma entries have absolute value<=1.
Each dense triple product has bound1024; doubled metric-corrected product
has bound2050. Bounded quartic summation has at most66 terms, vector weights
<=2, giving numerator bound132*2050²<2^30. The24-permutation replay has
bound528*2050²<2^32. Lambda has16 terms, well inside signed64.
All output and alias guards precede writes. Preserve failed preflight evidence.
