# Height 14 below 65536

In the [free deletion problem](FREE-DELETION.md), the top height
m=14 is impossible for Clifford multiplicity strictly below 65536.
This is only a height exclusion. Use the conventions, head bound,
and effective correction Delta of [FREE-62027](FREE-62027.md).
The new tests concern the whole top, not isolated diagonal entries.

## Missing channels in a return

Use the [incidence basis](RETURN02.md) for the polarized first
return H X, from S times Gj to S times Gi. Here Gj is the j-form
and Vh the gamma-traceless spinor h-form. Suppose the forward map
has zero image in Vh. Then the full composite, for each source
and target copy, vanishes there. For h <= m' = min(i,j), the
incidence operator M_m' is nonzero there (only contractions or
only insertions, with nonzero ladder coefficients). Relative to
it the coefficients of M_r are

    b_m' = 1
    b_(r-1) = b_r (r-h)(10-r-h)/((i-r+1)(j-r+1)).

Indeed EC on the **output** has eigenvalue (i-h)(10-i-h).
Subtract (i-r)(10-i-r) in the incidence recurrence to get the
numerator. Equivalently use the input eigenvalues with j in both
places. Thus the corresponding linear combination of coefficient
tensors vanishes for each source, also after reading each head
copy. The [implementation](ten_spectral14.rs) clears by 576 and
checks divisibility. The code uses only h <= m'.

Use the two length-11 head spaces (3111 and 3333) as in
[DUAL-HOOK](DUAL-HOOK.md). On every pass a source coefficient
is an evaluation against a multiplicity functional, hence belongs
to the previously allowed space for that species. The diagonal
binomial sum reads an arbitrary target functional. Restrict to
its image and repeat. This gives upper bounds even if only
selected rows are used. The modularly chosen rows are eliminated
again over the rationals. Support bits index the Gj; omission
bits index the Vh. A subset of a support is allowed by zero
extension. In the slot tables O,D,F are **nullities** (D includes
the occupied and rotated conditions).

* Omitting 3,4 on support 23 leaves zero on both heads
  ([log](ten_g4_short.log)). Here deleting r>=3 is equivalent:
  only the 4-to-4 block reaches these channels and its two
  evaluations are triangular. On support 27 the spectral
  version [leaves no G4](ten_none34.log).
* Omitting 1,2 on support 31 leaves only G4 at 3111 and
  nothing at 3333 ([omit 6](ten_spectral14.log#L103)).
* Omitting 2,3 on support 23 leaves one direction each on
  G1 and G4 at 3111, none at 3333
  ([omit 12](ten_spectral14.log#L14)). On these two columns
  the combined V0 test has nullity zero. The forward V0 test
  has modular nullity one with both coordinate projections
  nonzero. In particular its **G4-only column is nonzero**.
  This is a lower rank bound, not a claim of a rational kernel.
  The reduced basis has independent reductions, as checked
  in the reader. Thus use of V0 by G4 requires a G1 top, and
  also requires V0 surplus by the full dual rank.

## Cases

Use the [upper ledger](ten_peaks65537.log) and [package
costs](ten_v4_window.log) as in [FREE-46981](FREE-46981.md).
H1 with forms is covered by RETURN02. H2 requires 52988 including
5111, with no room for a second H2, G4, or a 5311 or V2
correction. The [short-hook proof](SEVEN-DISTANCE.md) still
works: 5311 is H2-only and both 5311 and V2 are tight. At V2
the loop on every feeder is invertible, so insertion of the
pure H2 kernel works even with G3 as another feeder. Only H2
and H1 reach 5111. On the marked 5111 copy all H1 boundaries
together cost at most 44 dimensions, by a single intertwiner
at the fixed unit label. Thus 576-231-44 > 209 as before.

Without G4 use RETURN02, DUAL-HOOK and [FREE-40000](FREE-40000.md).
With G4 use the [full combined tests](ten_d14_direct.log)
on V1,V2 (support 31), V4 (only G4 feeds), and V3 when G3
is absent. These force forward absence at tight channels.
Each G4 line requires at least three channels by
[the diagonal Johnson test](FREE-9592.md).

* If V2,V3,V4 are tight, use FREE-40000. At most one of
  these corrections fits with G4. With V3 correction the
  base is 57761; no G3 or Z correction fits, so V1,V2,V4
  vanish forward even with G2.
* With V2 correction, V4 is tight and U4=0. The 3-4 edge
  kills the G4 component of D3, the dual kernel. Any remainder
  is pure G3 and its 3-2 transfer gives a pure G3 functional
  in U2. This is impossible by FREE-40000: the F2 line
  satisfies occupied V0; extend by zero to D0 and use the
  0-1 edge to contradict pure F1. No V1 tightness is used.
  Hence D3=0, and tight V3 gives U3=0. Without G3 use
  support 23 above. With G3 but without G2 use support 27.
  With both, the base costs 61072 and no Z correction fits,
  so V1 also vanishes and G4 has only V0,V2.
* With V4 correction the base is 50721. If G3 joins, cost
  is at least 63118, so V1,V2 are tight; omit 6 excludes G3.
  Otherwise V2,V3 vanish. G4 must use V0,V1,V4. By omit 12
  this requires G1 and surplus S, besides surplus Z and V4.
  The mandatory keys 45,46; 42,43; 27; 27,28; 30,31 cost
  62589. Below 65536 all remaining upper packages can only
  be G0,G1 or surplus S. [Completing](ten_price14new.rs)
  with keys 0..27,42,43, as in the earlier height-14 search,
  gives [no completion in two nodes](ten_price14new.log).
  This allows even partial additions of the upper packages.
  The temporary height-13 edge is popped before this search.
  The support floor is eight by [EIGHT-SUPPORT](EIGHT-SUPPORT.md).
