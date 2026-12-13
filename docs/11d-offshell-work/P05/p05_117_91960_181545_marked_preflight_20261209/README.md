# 91960 and 181545: exact lowest marks, not occurrence tests

The 44[3] and 84[4] Cartan sources have respective doubled B5 highest weights [10,4,0,0,0] and [10,2,2,2,0]. The Weyl dimension check gives 91960 and 181545. Write k=w1, ell=w6/2, with k·ell=1, and take transverse highest isotropic x1=w2, x2=w3, x3=w4. The marked tensors are

- 91960: ell³ tensor (ell wedge x1) squared.
- 181545: ell⁴ tensor (ell wedge x1 wedge x2 wedge x3).

These are the extreme compact 44 and 84 in their respective Cartan products, since the lowest boost bands of the symmetric factors are the unique ell³ and ell⁴ lines, and the bottom Weyl/form factors have lowest boosts −2 and −1. The pure mark is trace-free (all pairings of its relevant vector legs vanish), and exterior antisymmetrization involving any extra ell slot vanishes. Boost-ordered PBW identifies each fixed-vector null coinvariant with its extreme compact summand. No choice of highest-intertwiner frame enters this check.

The Rust verifier constructs each exact split tensor, expands the signed bridge into normalized native coordinates and checks its sole coefficient. The 44 has +1 at [6,6,6;2,6;2,6]; contraction with k on each Weyl pair gives two minus signs. The form has −1 at [6,6,6,6;2,3,4,6]; its interior k sign at fourth exterior slot is −1. Thus the fixed-null detectors are respectively +x1² and +x1 wedge x2 wedge x3. The outer ordered tensor slots do not introduce a factorial.

On the matched trait pδ=k−2δell, (pδ·ell)^3 and (pδ·ell)^4 are both identically one. The new first-normal ordinary comparison therefore uses the old quotient functionals without rescaling or adding derivative terms. The verifier reads the authenticated signed ordinary records and recomputes both Q(i) pairings as +1: for TT the 231-coordinate normal/dual pair, and for the form the pinned 2A normal with dual 4 conjugate(A). The ordinary boundary-annihilating property is inherited from those pinned records; the symbolic null detector by itself is not that quotient map.

With δ=t², the momentum legs shift the references −3+3 and −4+4 to exponent zero. Both lowest marks have boost −5, so the invariant-order-zero raw exponent is d−5 and input sign A=−1. The positive half-trace agrees literally with the chosen representative on odd raw counts. Counts 1 and 3 enforce the necessary powers −4 and −2; count 5 permits the constant ordinary comparison. At higher boost μ the positive raw exponent is d+μ+2n; the negative deck rail has opposite raw parity and a separate t, hence exponent d+μ+1+2n. The receipt includes all constant-order negative slots. Neither rail can cancel a distinct Laurent coefficient at the same input and raw count.

These artifacts qualify the mark and ordinary read only. A complete good-prime source frame and an injective necessary pole panel, or a proof that its kernel is annihilated by the genuine ordinary comparator, can establish exclusion under the matched model. A surviving finite-panel kernel does not imply occurrence: one needs all regularity constraints, nonzero genuine ordinary value and a lift to the actual regular matched image. Neither highest charts nor physical reads were performed here.

Reproduce by building the Cargo release binary and passing the signed vstar-native-eight bridge, the bottom1144 ordinary receipt and the excited84 ordinary result as its three arguments.
