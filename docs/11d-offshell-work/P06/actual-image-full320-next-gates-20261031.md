# Next gates after the generic-nonnull 175|320 component bridge

The new component bridge closes old **field-level gauge retention** at
generic nonnull momentum. It does not close the physical-null or
off-shell questions. The next calculations must not treat its 495 old
gauge classes as a strict 32-charge module: the unchanged old
supersymmetry laws have a nonzero closure defect.

The first executable choice was the frozen-law chain-map gate, not a
broad null-lattice replay. The unchanged metric lift already misses
the physical 44 socle, so testing the new A3 and gravitino lifts at
null momentum cannot turn the **same** full bridge into a physical
`44+84|128` identification. The frozen-law gate has a smaller exact
witness and immediately determines whether the new component bridge
can intertwine the old laws without auxiliaries.

## Executed frozen-law gate

At the nonnull slice `p=e0`, charge pair `(0,0)`, the P04 frozen
fermion closure residual has 1,790 nonzero cells and exact rank 145
on the 320-dimensional fermion gauge quotient. Its first nonzero
full-matrix entry is row 33, column 33, value -108. An injective
strict chain map `T` into `I_sigma` would imply `T R_F=0`, since the
target charges close. Injectivity of the new bridge would force
`R_F=0`, contradicting that exact quotient entry and rank. Thus no
strict chain map preserving **both** this injective bridge and the
unchanged old component laws exists. The machine receipt is
`actual-image-full320-frozen-law-chainmap-no-go.json`, SHA-256
`d564e715a10596897024ea32cc5f36e04c244355cdef2c02429b52180daccf24`.
On the gauge quotient, the saved scaled identity is
`[D]=9[R_F]` because `9R_F=D+K_F H9_00` and the last term is gauge.
The independent proof audit is
`actual-image-full320-frozen-law-independent-audit-20261031.md`,
SHA-256 `2580b12a516955faf36a5ee177ee8af98ac769fc1efcec58b61e02e3548db4f0`.

This is a conditional no-go, not a failure of the component bridge.
Auxiliary fields and modified transformations remain the intended
way around it. For a frozen old-old law and a correction factoring
through one **total intermediate auxiliary space** in the `(0,0)`
fermion-return path at this slice, P04 gives a necessary
rank-at-least-145 correction. That is not 145 distinct fields, a
bound for arbitrary multi-path architectures, or a sufficient count
for full 32-charge closure.

## Gate A: intrinsic physical-null image class

Use the existing split generic-null DVR, with `s=p²`, its normalized
Spin(9) physical Morita frame, and the intrinsic lattice
`I_sigma=Fhat120(C_sigma)`. Transport the **same homogeneous source
maps** used in the nonnull bridge to one physical highest vector in
each old on-shell type: metric 44, three-form 84, gravitino 128.
The source constraints and gauge Ward are already polynomial
identities, but the image class must be computed in `I_sigma/sI_sigma`,
not in the pointwise image of `Fhat120 mod s`. No division by `s` is
allowed. Expand through the `s^8` bound implied by
`Fhat120²=c s^8 Fhat120`, then compare the intrinsic class and
radical parity with the known physical socle.

**Stop condition:** a nonzero correctly typed class on each
irreducible physical input would establish null retention for this
unchanged component bridge. A zero class or wrong radical parity on
any required type excludes that unchanged bridge from identifying the
physical socle. The saved metric transverse-44 orbit already fails
the physical-socle parity/valuation test, so this gate is primarily a
bounded audit of whether added A3 or gravitino classes provide a new
route. It cannot make the unchanged metric map a physical-44 witness.
The three-form subtest has an existing detailed contract in
`actual-image-a3-null-socle-next-gate-20261031.md`.

## Gate B: strict supercharge hull and auxiliary lower bound

At the reference nonnull momentum, `I_sigma` is 120 copies of the
unique graded irreducible `Cl_32` block of size `32768|32768`.
Compute the `Cl_32`-stable hull of the certified 175|320 component
image. In a fixed exact Morita frame, export the 120-dimensional
multiplicity coordinates of every old image column and take their
rank `r`. The resulting minimal invariant hull inside this carrier
has size `r*32768|r*32768`. This is an exact auxiliary-size lower
bound for any construction that keeps **these** component images and
uses their generated strict supermultiplet. It is not a proof that an
action or auxiliary elimination exists.

The smallest screen was even cheaper than the proposed seven-type
sample. The exact C+ `144+` gravitino highest already has Fock matrix
rank **120**. Its 8,791 nonzero matrix cells split into 90 weight
blocks, 80 of rank 1 and 10 of rank 4. Nonzero 120-pivot minors over
both `F_65521` and `F_65519` give a rational lower bound 120, and the
saved image rank gives the upper bound 120. The empty- and
filled-occupation Fock frames agree, as does column-oriented
elimination of the same source entries; deleting one complete rank-1 block
drops the measured rank to 119. The exact receipt is
`actual-image-full320-morita-hull-sample.json`, SHA-256
`732c772f2ffcda85909dbb79f2db027e6851acc0c73ae6fbe96de0664d1cc2c5`.
No full 495-column stream is needed: one retained old vector generates
the entire carrier as a strict `Cl_32` module at generic nonnull
momentum, of graded size `3,932,160|3,932,160`.

An intertwiner of the **unchanged** old component supersymmetry laws
into this strict hull is already ruled out by their nonzero closure
defect. The constructive question is different: whether an explicit
auxiliary presentation and modified transformations can realize the
old equations after elimination. That requires field, gauge,
constraint, action, and degree contracts before a universal solve.
