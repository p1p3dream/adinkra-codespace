# All 528 charge brackets on the actual selected 117

**Verdict:** all equation residuals are zero integrally on the true
selected field quotient, the matched parity-shifted equation lattice,
and their coinduced/pushout extension. No nonzero equation-proportional
residual was found: for these maps the bracket closes off shell modulo
the original genuine gauge, before imposing the strict equations.

## Binding the actual actions

The sealed standalone archive provides the cyclic single117 witness
and the true field/equation lattice intersections. It does not
provide a materialized matrix of each of the 32 charges on
73,400,320 selected coordinates. The action that is actually bound
is the restriction of the archived formula on genuine pullback
representatives:

    J: (x,l) ↦ (R_i x−U_i l, q_i l),
    U_i=d_A H̃_i−H̃_i d_L.

The active charges act by the archived graded tensor convention.
The pivotal 528-pair certificate binds the entire radical residual
to d_J K̂+K̂ d_J, with K̂ a **genuine pullback gauge primitive** by
its coefficient-quotient identity. The 136 radical pairs are not
claimed to have zero residual on arbitrary raw representatives.
In degree three K̂d_J vanishes because the primitive factors
through the relative presentation and L⁴=0. Thus the residual
maps into actual incoming gauge, not into an imposed field
equation. The remaining 136 active and 256 mixed identities
are strict already before taking the gauge quotient.

The selected generic subspace is invariant under these actual
charges, and its saturated integral field lattice is their
intersection with the genuine quotient. Restriction therefore
inherits the quotient identities. Shift strict equations by parity
with the negative conjugated charge so that D is an even
intertwiner. Then each equation residual R_S obeys
R_S D=D R_F=0. With the actual companion U, DU=δ, this gives
δR_S=0; S is torsion-free. The cancellation proves strict equation
closure over the trait, not only over its fraction field.

## Exact signed PBW check

Rust extracts the rank-one k and ell bilinears directly from the
pinned SQPGATE1 binary and checks their signed pairing for every
label. For each unordered pair including diagonal, it computes
the anticommutator-minus-scalar on the ascending ordered PBW basis
via exact insertion and contraction. The arithmetic coefficients are
integer polynomials in δ; no specialization or modular comparison
was used. Occupancies of the two labels and their partner labels
are explicit. Other labels affect the signs only through parity
in the intervening intervals, so all spectator parity cases are
enumerated (170,048 across 528 pairs). Both operators retain every
spectator label. Reversing just the sign of the contraction from
label 15 into label 0 yields the nonzero signed residual −4δ on
the empty word. All unmutated residuals vanish.

This check audits the exact PBW algebra acting on the selected
modules via the archive binding above. It is not a dense independent
replay of the old pullback homotopies, nor a per-entry recreation of
unarchived selected matrices.

## Coinduction and pushout

For H=Hom_O(B,F), Q_iφ(c)=φ(c e_i) so its residual evaluates as
φ(c(e_i e_j+e_j e_i−C_ij)), the PBW polynomial tested above.
The lack of a parity sign in right precomposition is intentional
for coinduction; it is a homogeneous left module action, not
the contragredient Ward dual. The map j(f)(c)=cf is equivariant with
the actual F action and parity. In H⊕S the pair residual is
the direct sum of the two zero residuals. The relation
(jf,−Df) is preserved since both j and D intertwine, so the
pushout also has strict zero residual. In this formulation the
off-diagonal action in any module splitting is determined by
these equivariant maps; it is not a separately chosen bracket.
This proof includes the enlarged symbol without imposing it.

Replay: compile check.rs in release mode and pass the SQPGATE1
path in SHA256SUMS. The files pin the full selected archive,
genuine-gauge bracket receipt, punctured charge-binding review,
coinduction audit and exact normal Clifford data. No prior
physical ranks or normal reads were rerun.
