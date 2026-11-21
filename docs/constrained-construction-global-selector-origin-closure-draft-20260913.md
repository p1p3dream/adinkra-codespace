# Withdrawn draft: origin closure selected by the global superspin equations

This draft is withdrawn. It incorrectly placed the selector target in a free
module. The actual operator is `Sigma:N_C -> N_C^197`, whose target may carry
origin torsion. Use
`constrained-construction-global-superspin-origin-tor-interface-gate-20260913.md`
instead. The text below is retained only to record the failed argument.

Let `A=C[p_0,...,p_10]/(p^2)`, let `N_C` be the actual constrained intrinsic
image module, and let `E` be the direct sum of the explicit slash and `Delta`
operators. Write

    K_eq=ker(E:N_C -> F),

where `F` is the finite free module containing all equation components. On
the punctured null cone, the selector theorem identifies `K_eq` with the
physical rank-256 subbundle `K_X`.

## 1. The equations choose the saturated closure

The quotient `N_C/K_eq` is isomorphic to `im E`, a submodule of the free
module `F`. Since `A` is a domain, `im E` is torsionfree. Therefore

    K_eq={x in N_C : x_eta belongs to (K_X)_eta}=K_sat.

Indeed, if a nonzero `f in A` has `f x in K_eq`, then `f E(x)=0` in the
torsionfree target, so `E(x)=0`. Conversely equality at the generic point
clears a nonzero denominator and the same argument applies.

Thus the global polynomial equations remove the previous ambiguity between
an unspecified closure and the closure inside the original intrinsic image.
They select `K_sat` canonically.

## 2. Exact role of origin torsion

Every `A`-torsion element of `N_C` maps to zero in the free equation target.
Hence

    Tor_A(N_C) subset K_eq,
    K_tf=K_eq/Tor_A(N_C).

The equations therefore retain every origin-supported torsion class in the
original carrier. This is not an error in the selector: it is forced for any
polynomial map from `N_C` to a torsionfree module. Removing those classes
requires passing explicitly to the torsionfree carrier before taking the
kernel.

The fiber of the module kernel at the origin need not equal the kernel of the
specialized equation matrix. The discrepancy is measured by the relevant
first Tor terms for the image and cokernel of `E`. No rank-256 origin claim
follows from the punctured-cone theorem.

## 3. Finite computational interface

The existing source and gauge saturation theorems give

    C=(J^2 : m^152),
    ker F_C=(H_10 : m^652),

with 9,920 explicit factored gauge generators. Pulling `E` back through
`F_C:C -> N_C` gives a finite presented numerator module

    P={u in C : E F_C(u)=0},

and the selected physical module is `P/ker F_C`. An exact origin computation
does not require a full matrix on `2^32` source components. It requires:

1. a factored presentation of `P` using the slash and 165 `Delta` rows;
2. saturation and syzygy computation only through the established source and
   gauge bounds, plus a separately proved selector bound if division occurs;
3. the degree-zero Betti and first-Tor data at the maximal ideal `m`;
4. comparison of `K_eq`, `K_tf`, and the specialized equation kernel.

Until that finite presentation is executed, the exact conclusion is that the
selector determines the saturated closure and isolates all remaining origin
ambiguity in `Tor_A(N_C)`. Local freeness, the origin fiber dimension, and a
minimal free resolution remain open.
