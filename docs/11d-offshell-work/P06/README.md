# P06 family gate: executable preflight, no promoted family

Date: 2026-10-31. This is progress on the P06 **admissibility interface**, not a complete full-32 auxiliary construction.

## Source/corpus outcome

Three published nearby proposals were checked, and none presently supplies the complete P06 contract:

- The published [four-charge 11D component construction](https://arxiv.org/abs/2101.11671) has `376|376` off-shell components modulo gauge and explicit reduced-symmetry laws. It closes only four manifest supercharges on four translations. Its fields cannot simply be promoted unchanged to strict generic full-32 closure, since `376` is not divisible by `32,768` in either parity.
- [Gates, Hu and Mak's 11D scan](https://arxiv.org/abs/2002.08502), especially its added note and table 5, identifies a spinor-superfield proposal `V=D^alpha Psi_alpha` with the desired representation inventory at adjacent levels. The paper states this as a prepotential conjecture. An inventory does not fix a gauge/constraint presentation, complete supersymmetry-descending maps or auxiliary elimination, so it is not yet a P06 family contract.
- [Nishino and Gates's spinor-superfield torsion proposal](https://arxiv.org/abs/hep-th/9602011) adds a `J_alpha` sector and identifies some possible auxiliaries through superspace Bianchi identities. It is explicitly a partial off-shell geometrical construction, not a supplied finite generic `32,768|32,768` field/gauge quotient with complete 32-charge component closure.

This is a bounded audit of those proposals, not a universal literature no-go. The original scalar and vector superfield representation scans may motivate a future family, but representation content by itself is not a complete operator contract. A separate [audit of the saved two-constraint rank-120 image](actual-constrained-image-boundary-20261031.md) finds a much more concrete **operator-defined** full-32 carrier. It passes the size gate as 120 minimal graded Clifford blocks, but lacks a finite image/gauge presentation, old-component retention map, complete coupling bounds and auxiliary action. Its direct physical quotient/splitting route is exactly excluded at the generic-null fiber, while equation-kernel routes remain open.

## Machine-readable interface and receipt

`family-contract.schema.json` lists the declarations required before a P06 family can be called bounded and complete: field, gauge and constraint `B5` representations with multiplicities and engineering weights; polynomial base and real structure; exact `G`, `T`, reducibility and `TG=0` witnesses; generic rank certificates; retention or nonretention of the old `175|320` classes; degree bounds on every transformation block; complete intertwiner basis and multiplicity checks; field-redefinition equivalences; and normalization branches. Schema validity alone is not mathematical certification.

`scripts/offshell11/screen_p06_family_preflight.py` is an exact integer preflight. For an explicitly declared finite, complexified, non-null generic quotient with strict full-32 closure, it applies the required `32,768` multiple to each parity. When a complete contract is supplied, it also checks arithmetic consistency between representation dimensions, declared ranks and quotient counts. It does **not** certify any input rank, source convention, map identity or closure law.

The negative fixture `published-four-charge-unchanged-promotion-preflight.json` deliberately hypothesizes that the source's same `376|376` finite quotient has all 32 charges with strict generic closure. The generated `published-four-charge-unchanged-promotion-screen.json` excludes exactly that hypothetical promotion. Its SHA-256 is `447dab2dc61d41b3a166aa1bab09a41375d1a7e6a47f2098fbde7d1d019a2e69`. If the 376 classes of each parity are retained in a first full-32 block, at least **32,392 additional effective classes per parity** are required. This does not refute the actual four-charge construction or a genuinely enlarged full-32 system.

The positive size-only fixture `actual-two-constraint-rank120-image-preflight.json` imports the saved constrained-source and image-kernel ranks. Its receipt `actual-two-constraint-rank120-image-screen.json`, SHA-256 `79862283245bddc427eb4aafc9b4a199161c18448371539461e2aec20333aeb9`, checks `4,206,821,376 - 4,198,957,056 = 7,864,320 = 120 * 65,536`. An odd Clifford generator then balances it to `3,932,160|3,932,160`. This demonstrates that the generic size gate alone is not an off-shell-solution test.

Run the gate and mutation controls with:

```sh
python3 scripts/offshell11/screen_p06_family_preflight.py \
  docs/11d-offshell-work/P06/published-four-charge-unchanged-promotion-preflight.json \
  --output docs/11d-offshell-work/P06/published-four-charge-unchanged-promotion-screen.json \
  --self-test
python3 scripts/offshell11/screen_p06_family_preflight.py \
  docs/11d-offshell-work/P06/actual-two-constraint-rank120-image-preflight.json \
  --output docs/11d-offshell-work/P06/actual-two-constraint-rank120-image-screen.json \
  --self-test
```

The self-tests establish that a four-charge declaration skips the full-32 size gate, while a hypothetical `32,768|32,768` declaration passes only the size gate and remains contract-incomplete. A synthetic arithmetic contract passes without being certified, and a one-unit declared-rank mutation is detected. The schema passes Draft 2020-12 validation. The preflight fixture intentionally fails the **complete-family** schema because its required maps and witnesses have not been supplied.

## Next gate

The prior [admissibility audit](admissibility-audit-20261031.md) specifies the first exact operator screen once a real family contract exists: compute complete gauge-descending old-to-auxiliary and auxiliary-to-old bases, project every allowed symmetrized composition into the P04 `20`-coordinate defect quotient, and exclude the family if the frozen class lies outside their span. A span hit is only necessary, not closure. No large GPU job is justified before representations, constraints and degree bounds are fixed.
