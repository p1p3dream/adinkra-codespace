# Correction to BOUNDARY: which way the page arrows run

This supersedes only the page-index paragraph of [BOUNDARY](BOUNDARY.md).
Its two arrows were reversed and their step lengths interchanged. The
vanishing test and 64 surviving classes for the nonzero isotropic **charge
label** are unchanged. This does not compute physical gauge cohomology.

Take vertical homology first. With X lowering doubled height h by one and
the resolution differential lowering i by one, total degree is h+i.
Page one is momentum Tor, page two its X-homology. The higher arrow is

    d_r : (h,i) -> (h-r,i+r-1).

Apply X, lift a vertical boundary, then repeat, with r horizontal steps
and r-1 inverse vertical steps. At (10,0) nothing can enter. The only
possible exports go to (8,1), (7,2), (6,3). On the indexed dual, use
the transposed label of lowering weight and keep the original i, now
with total degree h-i. The arrow ends at (h-r,i-r+1). Nothing leaves
(10,0); only (12,1), (13,2), (14,3) could supply an incoming class.
All six terms vanish already on page one: positive ordinary Tor has
absolute height at most two and stops at i=3. Equivalently the gap is
too large in either orientation. Finite charge-free resolutions give
zero total homology as before. This rules out mask 20 in that class,
not shared first images or general component resolutions.
