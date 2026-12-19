# P05: Nonzero aligned middle, outer rank two splits by literal probe response

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), nonzero common middle, and augmented ranks (3,3). Let H be the kernel of the common middle covector in the visible four-plane, and E the physical outer projection of H. This note treats dim E = 2. As dim H = 3, the kernel of this projection is exactly one TN line. The outer-rank-one case is separate.

## Both middle-to-outer ranks one are excluded

Each side's middle-to-outer map on E can have rank one or two. If both have rank one, E contains each distinct kernel line; that forces one of the four aligned quartic graph coordinates, and E is the span of the two lines. This does not follow from outer rank two alone.

On the common TN line, the two outer-channel probe rows have zero original graph and zero middle entries. The [literal eight-square test](six-rank-three-tn-line-20261202.md) ensures at least one of them is nonzero, regardless of the invisible coefficients. The augmented mismatch therefore has a nonzero kernel under projection to the graph and middle columns. Its rank on that projection is at most two. But the [prescribed-plane minor](p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.md) gives rank at least three on those very columns, on either side, independently of any TN lift. This excludes the both-response-rank-one stratum.

## Two pure-outer probe slices reduce to four graph points

A distinct stratum has the two-dimensional graph-zero probe slice supported entirely on the outer probes on each side. In particular, this is forced if both middle-to-outer responses have rank two and the two raw outer rows on the TN line are independent: projecting a probe slice to outer probes is injective when the response rank is two, so its TN middle row vanishes; the two independent pure-outer TN rows then span the slice.

On a pure-outer slice, the two middle entries of every channel row must be one common vector beta_i times its original graph amplitude. In the aligned physical coframe the middle probes of the two outer channels have disjoint slot support. For the first channel the only physical amplitudes are the two first-slot amplitudes; for the last channel only the two last-slot amplitudes occur. Each side has a known two-vector coefficient on its partner amplitude. In each slot the two sides' partner coefficients cannot both vanish, including at the two exceptional graph coordinates. Consequently E and the outer projection of the full four-plane have at most one direction per slot. Both must equal the direct sum of those two slot lines.

Away from the exceptional values, write the two slot lines with left and right amplitude ratios r_A and r_D. Each ratio must be finite and nonzero, because no partner coefficient is zero there. The common beta_i equation across the two outer channels gives an exact two-square for these ratios on either side. The ratios on opposite sides must be reciprocal. The two resulting homogeneous equations have the same quartic up to scale, with nonzero coefficient at infinity. Two of its roots are the exceptional graph coordinates -5267/19433 and 17007/5275. The other two are the roots of the irreducible quadratic in the receipt. At each exceptional value, the two-square is inconsistent if both own graph amplitudes are independent. Both sides must therefore have a pure partner direction. The unique allowed partner axis on each side pins an opposite singleton support, leaving the prescribed two-plane. This covers all four graph coordinates without dividing by a determinant at an exceptional value.

## What the probe lift does and does not show

After the full outer projection is pinned to E, subtract lifts of E from the transverse fourth row to choose its outer projection zero and its middle amplitude one. The middle-channel outer probes vanish on this row. Since the middle-channel responses on E span the two outer directions R_i of each probe slice at all four points, the graph-to-outer return on the transverse row lies in R_i too. The invisible coefficients are fixed by the middle probe equation. For each projected basis row and the pure middle row, the remaining outer conditions then form a common 16-by-14 affine system: six TN lift variables and eight probe-plane coefficients. Over each exact coefficient field its coefficient rank and all three augmented ranks are 12. The common TN lift freedom has dimension two.

Thus the four pinned points pass **this six-probe lift**, not the restricted-core, metric, sign allocation, or full tensor tests. The mixed response-rank cases and the rank-two responses with slices that are not both pure outer are not excluded.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_two_atlas.py) · [Exact factors, frames and rank receipts](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json).
