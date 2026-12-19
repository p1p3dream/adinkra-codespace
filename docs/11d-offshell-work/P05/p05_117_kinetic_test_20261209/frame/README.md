# Actual selected opposite generator frame

This is a source audit of the particular standalone 117 field and
its equation, not an identification of the 117 isotype with an
ordinary kinetic block.

The [standalone witness](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
selects the exact single117 column in the 140 gauge-protected
compact scalar frame. The [seed binding](../../p05_117_selected_highest_seed_preflight_20261208.md)
recombines its signed field and literal Euler equation. The tested
files single117-field-eta.json.gz and D_eta-single117-equation.json.gz
have SHA prefixes a5439eb4 and 8bc08b2b, respectively, fully pinned
by the executable. They contain graded evaluated compact Morita
coefficients at the fixed gravitational point, not homogeneous
lambda coefficients of arbitrary descendants. The left active
factor is restored explicitly. At left mask zero the field is
odd and the equation even in right/exterior parity, checked on every
archived label. A left charge changes the restored active parity.
The Laurent field representative is not presumed an integral
basis of the selected saturated lattice.

The opposite normalizer is \(g=iT\), where \(T=-1\) on native
radical labels and \(+1\) on active labels. This agrees with the
[opposite ordinary normalizer](../../p05_full32_ordinary_opposite_transport-20261203.md),
but the checker rebinds it to the actual native \(C\Gamma^v\):
all 11,264 entries (192 nonzero) are checked, exactly longitudinal
slots 1 and 6 change sign, and all nine transverse slots are fixed.
The inverse charge-label multipliers are \(-i\) active and \(+i\)
radical. Use insertion-normalized Fock charts; the minus chart's
empty vacuum is anchored by transporting the plus empty vacuum.
Changing the momentum/Clifford Gram reverses the annihilator
coefficient, not the creator. The radical Fourier orientation
is unchanged. The opposite phase on a degree-\(j\) lambda
coefficient at \((r,t,u,m)\) is
\[
 i^{2r-j+|t|+|u|-|m|}.
\]
The inverse lambda action supplies \(i^{2r-j}\), the two active
occupations \(i^{|t|+|u|}\), and the dual radical mask \(i^{-|m|}\).
At the opposite momentum the bare derivative terms are unchanged
and the momentum-normal multiplication term reverses sign.
No negative selected archive is assumed equal to the positive one.

## Exact trial

The [v2 result](selected-opposite-v2.json) audits the actual
order-zero equation row at \((r,u,m)=(1,15,32655)\).
All three incoming families contribute: active derivative,
radical wedge derivative and normal radical contraction.
Independent inverse selection of the Laurent preimages gives
plus equation \(-b\) and minus equation \(+b\), where
\[
 b=\frac{4479281783754708302461418822129589757378560}
 {458961804539403569549767}.
\]
Keeping the plus normal sign on the minus chart gives a
different exact value, recorded as a broken-sign control.
A left creator and its paired annihilator also obey opposite
charge conjugacy on an actual field and an actual equation
coordinate. The annihilator is \(+2\) at plus and \(-2\)
at minus; all 4,096 left occupation and charge-label cases
obey the phased covariance.

## Adjoint provenance and remaining gap

The [bare opposite scalar PBW pairing](../../p05_full32_scalar_opposite_ward-20261203.md)
uses parity \(P=(-1)^{\deg}\), raw word sign
\(E_d=(-1)^{d(d+1)/2}\), and the linear opposite transpose
\(K_-=P K_+^T\). The compact real structure is a separate
factor; complex conjugation is not a substitute for transpose.
The [unramified Ward determinant lemma](../../p05_full32_unramified_fock_ward-20261203.md)
compares to a reference Clifford form, not a perfect form on
the actual integral selected gauge quotient.

What remains is a gauge-descended perfect regular identification
\(S_+\to E_-^\vee\), or an explicit cyclic ambient pullback with
its selected saturation and normalization. Evaluated scalar
coefficients cannot be used to apply the top polynomial trace
to arbitrary field/equation products. The trial therefore checks
actual generator transport and its adjacent differential, not a
bilinear, integral pairing, or elementary factors. No physical
row or threshold test was replayed.
