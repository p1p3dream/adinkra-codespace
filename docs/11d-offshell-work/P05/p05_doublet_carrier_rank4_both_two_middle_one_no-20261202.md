# Original (2,2) excludes common middle rank one at full visible rank four

Fix the c=0 returns, total and visible rank four, original graph ranks (2,2), and rank one of the common physical middle projection. The augmented rank bound is three on each side. Thus each graph-zero probe slice has dimension at most one. The literal TN probe floor rules out a TN two-plane.

Let H be the kernel of the middle projection, of dimension three. Its physical outer projection E maps under the two middle-channel outer probe maps into the sum of their graph-zero slices, so dim E is at most two by injectivity of the joined eight-square. Consequently H contains a TN line; the TN floor makes this the entire TN intersection and forces dim E=2. On the TN line the two outer channels have zero middle-probe entries and cannot both vanish, by the invertible TN outer map on the TN row and its invisible deviation. Each graph-zero slice is therefore pure outer. Its middle-channel deviation vanishes, and the two reduced TN maps A,B are exchanged between partners. The slices are the same line h in the four outer probe coordinates.

Let J be the inverse of the joined middle-to-outer probe map on the eight physical outer coordinates. E must be the row space of diag(h,h)J, since it has dimension two and maps into h⊕h. For N a basis of the right kernel of [A B], write N0,N2 for its two four-row halves. The existence of the TN line requires det([hN0; hN2])=0. This is a homogeneous quadratic in h.

On either tensor, project the augmented graph mismatch to its two original graph columns and two middle probe columns. The line of pure outer probes is killed by this projection, so the projected rank is at most two. On the two rows of E, stack the first- and last-channel projected readouts on just the first side. The resulting 4×4 matrix depends only on the physical outer rows: neither the TN lift nor the invisible deviation enters these entries. All its 3-minors must vanish.

The sixteen 3-minors and the four coordinate multiples of the TN quadratic span the full twenty-dimensional space of homogeneous cubics in h. The coefficient determinant is 396 modulo 1009 with i mapped to 469, proving the same full span over the Gaussian rationals. Every nonzero projective h would have a nonzero coordinate cube, so all patches are excluded. No metric fit or signature assumption is needed.

This closes common middle rank one for original (2,2), not common middle rank two or the original (1,2)/(2,1) pairs.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_middle_one_no.py) · [Cubic span certificate](p05_doublet_carrier_rank4_both_two_middle_one_no-20261202.json).
