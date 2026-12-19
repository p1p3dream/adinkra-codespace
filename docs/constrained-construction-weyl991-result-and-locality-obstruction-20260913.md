# Weyl repair: pointwise image exists, the local curl coupling fails

September 13, 2026.

## Certified results

The saved mixed991 witness is

`3v=3(e17+e288)`, `r=600 Echi,q m_q(3v)`, at `q=e0`, timelike `p=e0`.

The input is in the old gravitino gauge-quotient kernel of `b_q`. Both
remaining homogeneous curl991 directions are killed by Echi as full maps.
Thus the residual cannot be adjusted by either surviving coefficient.

1. The kernel-D gate found `Dchi,q r=0` on **all 165** A3 coordinates.
   The ordinary-spinor contribution also vanished separately. This is not
   cancellation between two nonzero lower-fermion contributions.
2. The Weyl gate found a **characteristic-zero rational preimage** of r under
   `E_W(q)`, where `E_W(q)(W)_ab = sum_(i<j) W_ab|ij Gamma^ij q`.
   It exported the complete tensor W. Every original image equation, the
   projector identity `P540 W=540 W`, and an independent direct E_W
   contraction were verified exactly.
3. The specified covariant curl map
   `mW(q,psi)=P540[bar(q) Gamma_ab (p_c psi_d-p_d psi_c)]`
   does **not** produce a vector proportional to r. The first comparison is
   `r_0=-16128`, `(E_W mW)_0=1152`; 54 coordinates fail the exact cross-product
   proportionality test. Therefore no scalar coefficient of this map can
   cancel the saved mixed residual.

All scientific arithmetic ran on the device. The complete 1760 by 3025
matrix and Weyl projector preserve the verified Clifford-label partition;
this reduces the solve to 32 blocks, each with 55 output rows. The partition
is an exact support identity, not a rank extrapolation. Modular solutions
were accepted only after rational reconstruction and full integer checks.
Per-block denominators and the full preimage are in the binary receipt.

The first implementation passed normal/memcheck but failed synccheck on a
shared pivot-decision race. Its family is retained without a success seal.
Version 2 adds a barrier after every thread caches that decision. Normal,
memcheck, synccheck and replay all pass with identical reports and payloads.
All 34 source/input/artifact bindings were verified after local retrieval.

Seals:

- Kernel-D: `4829d67a2c5ebdeecb73d311555af155ac24f591b904c114bb54092c03cd542c`
- Weyl v2: `303f1f60e14dfa651acc05583edfce1c67600d015cc10281feeeb07857f3a34b`

## Why E_W is a legal zero-old-l coupling

W has pair antisymmetry, pair exchange symmetry, first Bianchi, and zero
Ricci trace. Gamma contraction of E_W is zero: its Gamma3 term is Bianchi
and its vector terms are Ricci traces. Hence its output lies in chi1408.

In `S(Dchi,E_W)`, the C Gamma3 term is antisymmetric in the two charges.
The remaining C Gamma1 coefficient is
`W_bc|aj+W_ca|bj+W_ab|cj`, which vanishes by Bianchi. These are the pinned
physical bilinear conventions checked by the kernel-D producer. Thus E_W
preserves strict BX with zero injection into the old gravitino, for all
Weyl inputs and all charges, not only on the saved witness.

## Bounded uniqueness of the degree-one repair map

Assume a Lorentz-equivariant map from the **full vector-spinor potential**
and a supercharge to W, polynomial and homogeneous of degree one in p,
with ordinary gauge invariance under `psi_a -> psi_a+p_a epsilon`.

Write the map as `p_c T^{ca} psi_a`. Gauge invariance for every p forces
`T^{(ca)}=0`, so it factors through the gravitino curl in `Lambda2 V tensor S`.
This is an algebraic polynomial statement, without inverse momentum factors.

The invariant spinor pairing identifies the two spinor slots with
`S tensor S = direct_sum_(r=0..5) Lambda^r V`. Thus the multiplicity of W
is computed in `Lambda2 V tensor Lambda^r V`.

- r=2 supplies the Weyl Young shape with column lengths (2,2) once.
- r=0,1,3 cannot supply that shape using metric contractions.
- r=4 has six vector slots. Its two-column (4,2) shape loses one index in
  each column under the only nonzero cross-column trace, giving (3,1),
  not (2,2). Tracing within an antisymmetric column is zero.
- The possible orientation-tensor contraction at r=5 uses all eleven
  slots: two curl indices, five Clifford indices, and four Weyl indices.
  It antisymmetrizes all four Weyl indices and vanishes by Bianchi.

Consequently the stated local, gauge-invariant degree-one space is one
 dimensional, represented by the candidate tested above. There is likewise
no Weyl channel in `S tensor S`, so W has no ordinary-zeta injection.
W occurs once in `S tensor chi1408`; the displayed E_W is its nonzero map.
Adding more Weyl copies cannot enlarge the effective coefficient span.

**Bounded conclusion:** a pure-Weyl, zero-old-l auxiliary addition cannot
repair the frozen 991 mixed chi-from-old-gravitino equation through local,
Lorentz-equivariant, degree-one, ordinary-gauge-invariant mW couplings.
One exact input already excludes that one-dimensional span. A full-kernel
solve for this excluded map would add no useful construction information.

This does not exclude other representations, changed old transformation
laws, higher derivative or nonlocal maps, constrained source modules,
changed gauge structure, or a source-defined quotient. Pointwise image
membership alone was insufficient precisely because it imposed none of
these polynomial and covariance constraints. No universal off-shell or
irreducibility no-go is claimed.

## Remaining blocks, without another component tower

For the existing 991 ansatz set eta=(chi1408,zeta32):

`Q_BF=[[b,D],[m,n]]`, `Q_FB=[[f,l],[s,E]]`.

Here bosons are `(B0,X)` and fermions `(F0,eta)`. Write S for the symmetric
sum over two supercharges and w for their translation bilinear.

| Block | Required equation | Status |
|---|---|---|
| B <- B | S(b,f)+S(D,s)=w I_B | Additional s term not solved |
| B <- X | S(b,l)+S(D,E)=0 | Certified strict compatibility |
| X <- B | S(m,f)+S(n,s)=0 | Not solved |
| X <- X | S(m,l)+S(n,E)=w I_X | Not solved |
| F <- F | S(f,b)+S(l,m)=w I_F | Certified in the frozen curl span |
| F <- eta | S(f,D)+S(l,n)=0 | Not solved |
| eta <- F | S(s,b)+S(E,m)=0 | Chi part obstructed; Weyl-only repair fails |
| eta <- eta | S(s,D)+S(E,n)=w I_eta | Not solved |

The old timelike gauge quotient has 175 bosons and 320 fermions. Adding
991 bosons and 1440 lower fermions gives 1166|1760, not a closed generic
32-supercharge module. A generic nondegenerate closed module requires at
least 32768 per parity. Source highest-weight copies are not independent
component embeddings with all required supercharge and gauge joins.

Stop this target-only component expansion here. The constructive question
is now whether a finite source-defined, gauge-aware quotient can inherit
closure from ordinary scalar U while retaining physical graviton data,
instead of appending more separately fitted blocks.
