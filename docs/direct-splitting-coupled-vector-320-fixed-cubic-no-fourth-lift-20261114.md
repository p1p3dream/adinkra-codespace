# Fixed cubic coupled source: fourth-order no-lift certificate

## Statement

Consider the displayed scalar-led cubic source in the coupled old four-form plus vector parent

\[
C_{\rm mix}=\ker\bigl(T_{330}(U_4)+P_{320}D(U_v)\bigr)
\]

along the momentum family \(p=t(v_1+s w_1)\). Its projected equation is certified through cubic order. **No polynomial fourth-order correction to that fixed cubic representative can cancel the \(t^4s^3\) coefficient.** The obstruction is already in the projected \(W_{320}\) equation; source constraints or gauge quotients cannot repair that particular fourth-order failure.

This is not a theorem excluding the coupled parent. A different cubic representative, a different leading source, or another parent can have a different fourth-order defect. It does not establish 11D off-shell irreducibility.

## Certificate

The [exact target separator](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_t4_s3_grade4_full275_exact_separator_v1.json), SHA `4be9de846b7b40d0a2f8df03a7bad3bf358134bff886cc78f090ba6631af6952`, has support on 35 target coordinates: 34 rows of the complete Spin(9)-invariant grade-four frame and one previously passing selected grade-four guard coordinate. It evaluates nonzero on the fixed cubic source's normalized \(t^4s^3\) residual. Its value in the saved integer normalization is

\[
-26021335377663192593250171516029396677154200808598605533056071824343040.
\]

The separator annihilates the complete recorded k5/k6 image. Direct exact assembly covers 275 explicit columns. Ten further vector-k5 scalar/null-leg columns are separately zero on all separator coordinates. Thus all **285** k5/k6 channels pair to zero. The 35-term dual was solved over the rationals from a 119-column independent image basis and verified, column by column, against all 275 explicit images. An independent rowwise reconstruction reproduces all zero pairings and the nonzero residual. The separator's seven saved inputs have zero stale hashes.

The fourth-order correction's source has theta degree ten. The ordinary theta derivative maps source radical grade \(k\) only to target radical grades \(k-1\) and \(k\). Because this separator is supported at target grades four and five, only source grades **4, 5, and 6** can contribute. The exact B4 character census gives 118 old four-form channels at k4; the vector highest-weight manifest gives four scalar/null-leg and ten vector9 channels. All **132 k4 channels** were reassembled directly and paired with the separator. Every pairing is zero, including channels with nonzero grade-three images. The old channel counts are 24 of type 36, 32 each of 84p and 84n, and 30 of type 126. The vector counts are four scalar/null-leg and ten vector9. The [inventory binder](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_t4_s3_fixed_cubic_no_lift_v1.json), SHA `fb454b96d58d831b99fb420abd4bca293a9cecb3f5af5c5511ee2e99306ff01a`, checks all **417** relevant channels and audits their bound inputs with zero stale hashes.

The momentum family and fixed source are transverse Spin(9)-invariant, and the projected operator is equivariant. If any polynomial correction, including a non-invariant one, solved the invariant fourth-order equation, averaging it over Spin(9) would give an invariant solution. The complete invariant channel census and the separator exclude that possibility in the stated parent and fixed-lower-representative category.

## Relation to the earlier positive tests

The accepted 29-term k4 correction closes all 100 invariant grade-three rows. A later 16-term k6 adjustment closes all 136 invariant grade-five rows. The corrected representative still leaves 36 of 136 grade-four rows nonzero. A 36-row fit using old-k5 36/126 channels exists, but it spoils previously passing guards. The exact separator shows that no rearrangement within the complete k4/k5/k6 inventory repairs the fixed cubic source. Accordingly, testing grades six and seven for that same representative cannot produce a fourth-order lift.

The next physically decisive gate is the intrinsic generic-null scalar/odd-16 image lattice of the coupled kernel, not another projector batch for this failed fixed source. That gate asks whether a different coupled source can carry a primitive scalar head with the required supercharge and null-rotation structure.
