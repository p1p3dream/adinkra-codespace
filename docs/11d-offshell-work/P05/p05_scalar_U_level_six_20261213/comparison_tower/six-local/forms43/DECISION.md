# Two 45,44,43 supports: overlap of short first images is impossible

Scope: (45,44,43,28,27,8) and (45,44,43,28,27,18) only, under the archived characteristic-zero strict Spin(11)-equivariant free-deletion assumptions. Both full supports are excluded. No claim about different supports, nonfree quotients or wave modules.

## Orientation in the mixed top

The two literal height-14 rows have singlet and vector counts that sum to zero. Nonnegativity kills both, forcing x44=x45+x43. Write b=x43 for the G2 top multiplicity and a=x45 for G3 (both positive). The total first capacity on V2=3311 and V3=3331 is exactly their input multiplicity in S tensor top, respectively a+b and a. Here V0=S and V1=Z (128); G_j denotes the vector exterior grade.

Let A_i,D_i be the forward and dual first kernel multiplicities on V_i. The two positive diagonal transfers on V2 (one for each form spectator) make the total diagonal multiplicity block invertible, since the vector intertwiner on V2 is unique. The V3 loop is likewise invertible on the G3 copies. Thus the tight cases give exact annihilator pairs, with the corresponding diagonal scaling. The positive V3-to-V2 transfer on the G3 spectator inserts D3 into the pure G3 part of D2 (up to invertible scalars), since D3 annihilates the G3 projection of A2 and the V2 diagonal block preserves the two spectator summands. A nonzero D3 would therefore give a pure G3 dual line missing V2 and V3, forbidden by the FORM-TOPS short-line cube and head argument. Hence D3=0 and A3 is full. The reverse orthogonality now forces D2 into the pure G2 multiplicities; a line there would be a short dual G2, again forbidden. Thus D2=0, A2 is full, and the original G2 and G3 first images have only S,Z. Moreover ker Y in the first layer has no V2,V3, because the dual maps fill their exact capacities.

The FORM-TOPS alternating-row obstruction removes the S output on each pure original G3 line. It applies line by line even with the other top present: the return identity on the entire top is scalar times the identity on that input, so its singlet-spinor output test for one G3 line does not require absence of a G2 spectator. Therefore G3 has only Z, while G2 may use S,Z. Each Z multiplicity map is injective: for G3 it is the only first channel, and a pure G2 line without Z would have fixed-q image in a single 16, contrary to injection of the 36 for a unit q.

## New fixed-q containment

Work in a compact invariant real form and take a real unit spinor label q. Let E be the transverse vector of dimension 9. Write Z inside E tensor S as the kernel of gamma trace. For traceless symmetric H on E define

    B_q(H)_i = sum_j H_ij gamma_j q.

The gamma trace of B_q(H) is tr(H)q=0, so B_q(H) lies in Z. The nine vectors gamma_j q are orthonormal (the unequal products are skew). Hence B_q is an isometry for the Frobenius metric and its adjoint Pi_q: Z -> Sym^2_0(E) has rank 44 and kernel dimension 84.

In the changed coordinates u_i=gamma_i w_i on E tensor S, the normalized Z first projection of a coordinate form I of degree j is

    u_i = (1_{i in I} - j/9) gamma_I q.

This is the FORM-TOPS contraction with the gamma trace subtracted. Its pairing with B_q(H) for diagonal H is a multiple of <q,gamma_I q>, which vanishes for j=2 and 3. The identity holds for every symmetric traceless H by orthogonal diagonalization and equivariance, allowing arbitrary q and I after rotation. Thus Pi_q kills both form images. The G3 image has rank 84 by the single-charge injection and the pure Z first channel, so the universal fixed-q G3 image is exactly ker Pi_q. The universal G2 Z image is contained in it. The literal signed Rust test checks all degree-2 and degree-3 masks against all 44 H directions, and checks the exact adjoint Gram in sixteen real unit controls; the argument gives containment for every real unit q.

Now suppose a nonzero Z multiplicity lies in both joint Z first images. Choose a G2 top multiplicity line and a G3 line mapping to that same Z direction. At fixed q the possible S part of the G2 image has rank at most 16, leaving a nonzero subspace of its 36-dimensional input with zero S component. Its output lies in the very same Z copy as the G3 line, and by containment equals an output from the G3 line (zero is allowed). This contradicts the unit-charge injection on the direct sum of the two top types. Therefore the Z multiplicity images are disjoint. The argument does not assume the G2 S projection is zero.

## Apply the short two-form bound without shared cycles

Let L_(2),L_(3) denote the joint first images of the G2 and G3 tops. These submodules are disjoint: their Z images are disjoint, and G3 has no S. For unit q, exactness of X(q) at the first layer makes its cycles equal X(q) applied to the full top. Intersecting with L_(2) now leaves exactly X(q) applied to the G2 top, dimension 36b. As dim L_(2) >= 128b, its image under X(q) has dimension at least 92b.

Every pure G2 short line has no third words by the archived FORM-TOPS cube check, so each of its two-letter vectors is an X(q)-cycle and is hit from the first layer. Every such vector is also killed by the opposite labels. Its first-layer preimage is in ker Y: commute Y through X(q) and use X(q) injection on the whole top. Take the unit q fixed by the torus whose character quotient is by the all-one line. The G4 weight (2,2,-2,-2) modulo that line is absent from the S,Z types of ker Y (archived exact weight control). Thus G4 cannot occur in the G2 short two-letter image. The archived FORM-TOPS pair calculation, now with G4 absent, bounds this image by 54 per pure G2 top line (the residual even-axis-mask coefficient count is 9+9+36). It is a calculation on one short line, independent of other top types. Summing over a basis of the G2 multiplicity space gives at most 54b for all its two-letter images, contradicting the required 92b. The no-overlap step above is what permits the 36b cycle subtraction rather than 36b+84a.

Source hashes and exact receipts are in inputs.sha256 and decision.sha256. Only the two assigned supports and the new fixed-charge containment were computed. The cube, alternating-row and mask bounds were reused, not replayed.
