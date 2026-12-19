# All input ratios fail for the upper slots plus the first m=2 symbol

The [first join](scalar-superfield-pure-spinor-raw-n8-m2-first-join-20261201.md) stores both input columns separately for every operator, in separating coordinates for the actual polynomial field and its differential. This permits a stronger test without reevaluating any operator: allow **independent coefficients on the two inputs for each operator**. This includes every common-input product, and can only enlarge the accessible field space.

Let D be the actual incoming exact image (rank 12), L the paired field columns, and C the outgoing differential. With CD=0, the dimension of accessible cohomology is rank([D,L]) - 12 - rank(CL). Indeed C on D+im L has image im(CL); its kernel modulo D is exactly the space in question.

| Paired columns (separate inputs) | rank([D,L]) | rank(CL) | Accessible cohomology |
|---|---:|---:|---:|
| All 13 upper-slot operators | 24 | 12 | 0 |
| Above plus first m=2 operator | 25 | 13 | 0 |

The ranks were computed over the rationals from the [first join receipt](scalar-superfield-pure-spinor-raw-n8-m2-first-join-20261201.json) (SHA-256 f741d32c4264c63813604b9248849cdc20f0c0af1d865d679e43e6573737fe20) and its bound [actual exact-image receipt](scalar-superfield-pure-spinor-raw-n8-actual-image-20261201.json). To reproduce, concatenate the two 13-entry vectors on each row of upper_two_products_Y3; repeat for upper_two_products_d3. Append each corresponding two-entry m2 vector for the second test. Prepend the 16 incoming columns (all but the last entry in exact_image_and_field_rows) on the field side only. The field rows use the 47 separating coordinates, the differential rows use 31. The new pair additionally obeys 4 L44 + 13 L84 = 0 on all 47 coordinates, but the proof does not need that relation.

**Consequence.** Even unrestricted sums on distinct inputs in this 14-operator family cannot reach the physical class. No pencil or exceptional-ratio test remains for this family. This does not exclude the untested m=2,1,0 operators. Under the pinned 26-dimensional field-panel and rank-13 differential counts, the enlarged space D+im L is a hyperplane, and its differential already spans the whole closure image. A new evaluated product outside that hyperplane therefore forces one physical class in the *relaxed* span. Still recover a single operator acting on a common input before claiming the intended extraction.
