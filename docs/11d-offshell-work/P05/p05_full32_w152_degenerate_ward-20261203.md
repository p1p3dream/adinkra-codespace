# The degenerate W152 Ward cases cannot retain the stationary old kinetic

On the same selected real rational \(120\oplus(16_+\oplus16_-)_\mathbb R\) timelike carrier, the generic Ward multiplicity ranks are exactly \(0,32,120,152\). None of the generically degenerate cases reproduces the ordinary stationary action. No assertion about an actual gauge image at null follows from this classification.

## Real opposite-time commutant

Over \(F=\mathbb R(t)\), the full \(32\)-charge Clifford algebra on \(p=t e_0\) is split. Use the signed valise reference, with the correct grading reversal on the spinor multiplicity, and pull back the kinetic by \(U(-t)^T K(t)U(t)\), not by the same-time transpose. Comparing with the definite reference Ward form reduces the action to one matrix in the real compact multiplicity commutant,
\[
 a(t) I_{120}\ \oplus\ \bigl(b(t) I_{32}+c(t)J\bigr),\qquad J^2=-1,\quad J^T=-J.
\]
The three-form is absolutely irreducible; the real conjugate spinor pair is irreducible of complex type and its endomorphism field is \(F(i)\). The two blocks cannot mix. This joint reference exists rationally: the dimensions of the compact-and-Clifford intertwiner spaces are preserved by solving the linear equations after field extension, and the combined evaluation is an isomorphism there. No real split into the individual complex \(16\)'s is used.

Formal opposite symmetry in the rational valise gives \(a,b\) even and \(c\) odd in \(t\), not \(c=0\). The compact normalizer conjugates \(J\) to \(-J\), consistent with the sign of the odd term. A complex eigenvalue \(b\pm i c\) cannot vanish alone over the real line: \(b^2+c^2=0\) in \(\mathbb R(t)\) implies \(b=c=0\), for example by evaluating at real \(t\) away from poles. Thus the real spinor-pair block has either rank zero or rank 32 in multiplicity. All four rank cases occur at the level of Ward forms by taking the corresponding real scalar blocks nonzero or zero.

## Actual generic gauge and stationary comparison

| Kinetic multiplicity rank | Generic radical | Generic quotient if the whole radical is actual gauge | Result under the stated old-action requirement |
|---:|---|---|---|
| 0 | \(120\) and real spinor pair | Zero | The action is zero. |
| 32 | \(120\) | Only real spinor pair, \(1{,}048{,}576\) per parity | No traceless metric \(54\) remains. |
| 120 | Real spinor pair | Only real \(120\), \(3{,}932{,}160\) per parity | The stationary leading sign is semidefinite. |
| 152 | None | Full selected carrier, \(4{,}980{,}736\) per parity | Not a degenerate case; the separate unchanged-lattice null objection applies. |

An actual regular gauge image is a compact-and-charge-invariant submodule of the generic radical, not a synonym for it. Rationally, each of the two inequivalent radical types is simple under the joint action. When only one is radical the covariant gauge image either spans that whole type generically or is zero. If both are radical the allowed generic images are their invariant sums, but the action remains zero. These statements do not require the actual image lattice to be saturated. If the gauge is absent or nonsaturated, the kinetic still factors through the same nondegenerate support. Null torsion or a different special fibre does not add a second rational kinetic block.

For rank 120, the real one-\(120\) stationary sign argument applies directly. In each parity the normalized retained action has the formal pullback \(a(t)\Phi(-t)^T G_\pi\Phi(t)\), with \(G_\pi\) definite. Any nonzero leading Laurent matrix \(L\) gives a leading coefficient proportional to \(L^T G_\pi L\), nonzero semidefinite up to an overall sign. This cannot reproduce the authenticated ordinary mixed inertias \((174,1)\) and \((288,32)\). The same argument applies to the kinetic support if the spinor radical is left ungauged; it does not call the remaining field quotient one-copy.

For rank 32, **do not apply** that scalar definiteness argument to \(bI+cJ\). An odd skew component can change leading signatures of formal stationary pullbacks. Instead the exact reversed-parity character of the surviving spinor pair has no ordinary traceless metric \(54\), while its required stationary block is \(+\tfrac14\) times the Frobenius form. An equivariant stationary lift from the actual old \(54\) has zero projection to the kinetic support, so this entire stationary block vanishes. If stationary solutions exist for all inputs, a compact-equivariant linear choice can be made by complete reducibility (or by averaging the inhomogeneous linear equations); arbitrary homogeneous additions do not change the induced stationary form. Thus even a consistent singular auxiliary block or an ungauged \(120\) radical cannot supply the missing metric term.

None of the degenerate cases survives under the same ordinary stationary requirement. A changed presentation must add a kinetic-support channel, change the generic joint quotient, or drop this stationary-action comparison in favor of a different explicitly specified observable. No enlargement of the special kernel is authorized as gauge.

Replay with NumPy and SymPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_w152_degenerate_ward.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_w152_degenerate_ward-20261203.json

Receipt SHA-256: 68ce4ab1d23d78bbc2d540a27b24c548681502ae1ae728bb82ed2495a62e37a9.
