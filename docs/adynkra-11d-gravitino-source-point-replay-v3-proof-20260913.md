# Independent gravitino source replay at a pure-spinor point

## Result and strict scope

Over F_65521, the GPU finds a pure spinor from e0+24297 e1, then applies
four spatial Clifford rotors. The final vector has 16 nonzero coordinates.
All eleven pure quadrics vanish. The raw BF, HB, HF, H2 and H3 payloads
are polarized directly to construct the four-step source inclusion.
The fitted six-channel HF expression is not used to produce this output.

Every theta-four coefficient for every one of the 352 gravitino inputs
is produced: 12657920 entries. Contraction k=lambda partial_theta then
vanishes on all 1745920 theta-three output slots. All 41416 theta catalog
entries pass rank/unrank checks. The exported source polynomial is closed
at this point. Normal execution took 0.377355s, replay 0.341528s.

The comparison uses three displayed tensor structures in the physical
Clifford convention. Put chi^a_mu=theta C Gamma^a psi_mu, and likewise chi^ab.
With Y_cd=sum_r eta_r v^r v^d w^(rc), the structures are

    A1 = sum_(c,mu) eta_c Y_(c,mu) chi^c_mu,
    A2 = sum_(c,mu) eta_c Y_(mu,c) chi^c_mu,
    B  = sum_(a,b,mu) eta_a eta_b v^a v^b v^mu chi^(ab)_mu.

Every theta-four/input coefficient contributes to an exact row-space
reduction, including cancellations among all three shapes. The candidate
rank is 2 and the augmented rank including the actual representative is 3.
Therefore this representative is not in that span at the tested point.
This is not a universal nonexistence result or an error in the published
superfield. Gauge representatives, spinor-trace components, and printed
index conventions must be joined separately. A point result is not a
proof of global polynomial equality or of a characteristic-zero theorem.

## Controls and preserved failures

Omitting the HF path changes 4034712 coefficients but leaves the result
closed at this pure-spinor point. Closure alone therefore cannot detect
this omission. Version 1 incorrectly required the omission to break
closure and stopped at that requirement, with no sanitizer error.

Version 2 introduced a deterministic coefficient-mutation control but an
over-broad text edit left the old final pass condition in place. It also
stopped despite correct production checks. Version 3 corrects only that
pass condition. Both earlier producers and failures are retained.

The replacement control adds one theta-four monomial containing a
coordinate with nonzero lambda to an otherwise unmodified copy of Phi.
Its k-image is necessarily nonzero. It produces two residuals, as required.
This artificial control validates the closure checker; it is not an
argument that an omitted physical path must fail the same check.

Memcheck, synccheck, normal execution and replay all pass in version 3,
with identical result and payload. SHA256:
7728c26ae77773e025e6cdf3c6a89d67281b7ba5a6e5e65aa1c5eca7f1e5f2fd.

The next bounded diagnostic is to separate gamma-trace and gamma-traceless
input sectors before deciding whether the mismatch requires a source
homotopy. No full published normalization or irreducibility is claimed.
