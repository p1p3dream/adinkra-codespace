# One new actual graviton source preimage

All four modes passed. Seal:

`0914fabef1d94c51093bc9e1476c714174ce73e131bb615c217a08c31f85c513`.

All32 local input/artifact bindings match. Runtime: normal1.469s, memcheck17.592s, synccheck1.693s, replay1.427s. The shared-lock process has finished; no further GPU job is queued from this task.

## Literal field witness

For the fixed physical transverse basis vector h=e0, the degree28 source component has256 nonzero coefficients among the8960 tested active-degree1/radical-degree3 possibilities. One explicit coordinate is

    theta mask4294901565: coefficient -1/6144.

Equivalently, the monomial contains every canonical theta index except1,6,7,16. It is the complement of radical D indices1,6,7 and active D index16. All coefficients share the recorded rational denominator; no relative field normalization was discarded.

The full source is the factorized inverse-Morita preimage specified in the frozen recipe. It has radical Weyl degree3 and active odd degrees1 through15, hence possible theta levels14,16,...,28. This gate expands only its theta28 component, not the full source.

## Exact convention and arithmetic checks

-1,048,576 canonical right-Q dual pairing identities pass.
-576 active/radical trace-dual normalization checks pass.
-2,293,760 independent packed/direct Weyl-word checks pass.
-The first raised physical leg has zero support outside the128 block.
-One independent witness contraction using trace((J W U) C) agrees with trace(W U C J) as a reduced rational Gaussian coefficient.
-Eight wrong-pairing-sign residuals are detected.
-All products use guarded integer arithmetic, with global content removal bound to its denominator.

The physical charge dual is C_F J^-1h, not an unproved Gram adjoint. The hardcoded scalar preimage is explicitly bound to seal71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658. The full factored map has Ftilde-image h tensor m(s), with the actual intrinsic image generator m(s), not its saturated vector m/s3.

## Scope

This is a genuine new local-frame ordinary-superfield representative of the intrinsic physical class, not a descendant of the excluded old theta16 graviton orbit. It does not provide a strict SUSY splitting into the unrestricted source: the appropriate source object is the inverse image of the physical submodule under Fbar, with its kernel.

The nonzero theta28 component has null boost-1, whereas a polynomial in the physical null momentum multiplying an unchanged transverse metric has nonnegative boost. Therefore this exact representative cannot simply be declared a global polynomial Lorentz metric lift. A kernel-equivalent representative may have different level components. The theta22/Weyl alternative has compatible boost+2 but requires an actual source embedding and image test.

No66-component gauge map,84/128 field joins, global polynomial locality, equality with the selected constrained source, or off-shell irreducibility is claimed.
