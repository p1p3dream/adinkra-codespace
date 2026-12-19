# Finite leading-source comparison module

At p=0 the actual gravitino representative has degree lambda^3 theta^4.
Let W=V tensor S be the 352-dimensional vector-spinor. Let I be the ideal
of the eleven pure-spinor quadrics f^a=lambda C Gamma^a lambda, and
Gamma=Sym(S)/I. A polynomial gauge comparison has the form

    Phi_psi - U_published C = k Lambda + sum_a f^a R_a,
    k=lambda partial_theta.

C is Lorentz equivariant on W. Over the complexified Lorentz group, W is
a sum of the inequivalent spinor 32 and gamma-traceless 320; consequently
C has two scalar parameters before other physical normalization conditions.
No inverse lambda coordinate or inverse momentum is allowed.

The allowed degrees are forced, not extrapolated from a run of zeros:
Lambda has degree lambda^2 theta^5 and R has degree lambda theta^4.
The full equivariant spaces are therefore

 H_lambda = Hom_Spin(W, Sym^2(S) tensor Exterior^5(S)),
 H_R      = Hom_Spin(W, V tensor S tensor Exterior^4(S)),
 H_target = Hom_Spin(W, Sym^3(S) tensor Exterior^4(S)).

At lambda degree 2, Gamma_2=Sym^2(S)-V in the representation ring.
At degree 3, Gamma_3=Sym^3(S)-V tensor S: the first ideal syzygies have
internal degree 4 in the bound minimal resolution, so none is lost here.
These give the corresponding quotient-space dimensions. Separately count
spinor-input channels and subtract them from W-input counts to obtain the
320-input channels. Character subtraction here is justified by these
specific exact sequences, not assumed for an arbitrary map.

The next GPU inventory enumerates weights, verifies exterior characters by
an independent generating-function recurrence, checks Weyl invariance, and
uses signed Weyl sums to count invariant tensors. Benchmarks are
End_Spin(W)=2, invariants in Sym^2(S)=0, in S tensor S=1, and in
Exterior^2(S)=1. Keep an unsigned-Weyl-sum control.

The inventory is not the differential matrix, a homotopy witness, or a
proof that the two source representatives have matching cohomology classes.
It bounds a specific leading-order comparison problem. Higher momentum,
interactions, scalar-U reduction and irreducibility remain separate.
