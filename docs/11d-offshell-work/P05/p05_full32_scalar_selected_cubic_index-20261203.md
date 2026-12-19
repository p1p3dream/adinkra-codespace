# Deleting the other 120 removes every depth-six lift in the cubic envelope

Keep the literal positive three-form copy and *all* right exterior bands 0,1,3 and their complements. The complete saturated trait for this choice has highest radical degree **five**, not six. Its determinant also misses the ordinary simple-wave order, regardless of how the retained kinetic multiplicities mix. This is a result for this selection, not for every scalar subspace or field/gauge complex.

## From one orbit to all parameters

Let F_r denote vectors whose first nonzero radical coefficient has degree at least r. Conjugation by the radical volume separates even and odd radical degrees. It commutes with deleting the negative right three-form copy because on the two 120s the right volume is X times the commuting transverse reflection. Thus a deleted component in one parity panel cannot cancel a component in the other. These panel parities are not the boson and fermion field parities.

The [full envelope calculation](p05_full32_scalar_cubic_envelope-20261203.md) gives the entire even kernel through degree four: one constant-layer vector and fifteen weighted-coordinate vectors per XOR class. In the normalized degree-two sign panel their pair coefficients are respectively -12 and -10(d_i+d_j) with sum d_i=0. Undoing the common Clifford sandwich sign and restoring arbitrary simple-module inputs gives the general pair entry
$$
 a_i a_j(\psi_i+\psi_j),\quad i<j,
$$
with sixteen independent spectator spinors for each free active left vector. Indeed the constant part supplies the mean and the fifteen differences supply its complement; right multiplication transfers the XOR-zero model to all inputs and commutes with these left Clifford factors. The pair projection alone determines these parameters, since all pair sums vanish only for the zero tuple. The [literal orbit reconstruction](p05_full32_scalar_depth6_orbit-20261203.md) fixes the exchanged degree-14 entry on the even panel. For spectator volume sign +, deletion requires that every contraction with the transverse 36 vanish; for sign -, it requires all 84 contractions to vanish.

For each transverse coefficient matrix M this contraction is the linear map
$$
 (\psi_i)\longmapsto \sum_{i<j}M_{ij}a_i a_j(\psi_i+\psi_j).
$$
The checker rebuilds M from the archived gammas (36 double products, 84 triple products), with the same phases as the orbit certificate up to row units. It represents the sixteen a_i by the eight Jordan-Wigner X,Y pairs. The volume sign is occupation parity since i^8=1. Reducing at 101 with i=10, the two stacked maps have respectively 4,608 and 10,752 rows on 2,048 columns each. Each Gram matrix splits into eight components of size 256 with rank 256 in every component. Row phase removal is verified constant across the nonzero entries of each transverse matrix. The full-column minors prove injectivity in characteristic zero. This excludes every even depth-six vector from the selected carrier, not just the previously reconstructed symmetric orbit.

The only odd kernel through degree five is the constant-layer orbit. Independently confirmed in the [odd-orbit calculation](p05_full32_scalar_odd_depth7_orbit-20261203.md), its deleted projection uses the opposite spectator half on each sector. The checker finds rank 128 on each half for the constant-spinor contraction, hence no such odd vector survives either.

## Exact remaining filtration and determinant

The other bands alone (sizes 0,1,3 and complements) have ranks 1,16,121,576 on degree sets 0; 1; 0+2; 1+3, respectively. These reach the full row counts. Consequently arbitrary two-form input can be compensated through degree three by other bands, separately on both radical parities. For 0<=r<=4 the deleted-copy projection from F_r is thus onto its entire target, of size 120 times 65,536. At r=5 the even part has already been excluded. The full odd panel through degree three leaves 697-576=121 units of 65,536. It still projects onto all right pair inputs of that parity by the other-band row bound. Deletion removes 60 units: the odd deleted space is one of two spectator-volume halves for each of its 120 polarizations, with 128 of 256 spectator components each. The remaining F_5 has 61 units. F_6 is zero by the two injectivity checks above.

Taking successive differences gives layer counts in degrees 0 through 5:
$$
 1,16,120,560,516,61 \qquad(\text{units of }65{,}536).
$$
The opposite lattice has equal depths by conjugation and PBW reversion. The weighted degree sum is 4,305 times 65,536. Hence the [determinant test](p05_full32_scalar_cubic_index-20261203.md) gives reduced weight zero modulo 64, against a required 63. The selected *bare*, generically nondegenerate presentation cannot have exactly 256 simple elementary zeros in delta and all other factors units. This does not use the assumption that the ordinary mode sits in the earlier W152 degree-two slot. A different gauge quotient must be tested on its actual induced kinetic.

[Checker](../../../scripts/offshell11/p05_full32_scalar_selected_cubic_index.py) and [receipt](p05_full32_scalar_selected_cubic_index-20261203.json), SHA-256 87ff8335e7800559d08e905dac6a8c42a5447f6327a6f9eb11db8e3a6bff5637.
