# All top transverse strict null gauges fail at the first normal step

19 November 2026. The full first-normal obstruction has zero kernel on the top transverse strict matter gauges. In particular **none of the actual 6,400-dimensional gauge image** used for the connected-little-group-equivariant split can extend as a curvature-flat strict shift modulo \(q^2\), with \(q=p^2\). This is a stronger statement for that image than the earlier universal upper bound at order 11.

## Exact rank on the active algebra

The [first-normal derivation](physical-fk-frozen-strict-first-normal-obstruction-20261119.md) eliminates the unique longitudinal degree-15 correction and projects the remaining literal Rarita curl against 129 exact left annihilators of the degree-14 correction matrix. It gives a \(129\times36\) matrix over the active Clifford algebra, with 19,104 rational PBW coefficient records of active degree at most two. Zero of its value is necessary and sufficient for a first-normal flat **potential** lift of a top transverse input.

The active Clifford algebra is a full matrix algebra over the pinned complex field. On a 256-dimensional minimal module the obstruction has 9,216 input coordinates. Each ordered active PBW word acts by an exact signed Gaussian Fock permutation. All 65,536 generator anticommutator cells verify that this is a representation of the pinned normalized algebra. After grouping basis labels by XOR shifts of the eight Fock bits, the actual operator has **sixteen \(1,920\times576\) independent blocks**, with nine identically zero Clifford output rows dropped. Every one of the 36 input forms is retained in every block.

The RTX 4090 returned rank **576** in each block at both specializations \(i=16,-16\) modulo 257. All 32 staged file hashes match the production inputs. The 32 device elimination events total 2.58 seconds, excluding packing, startup and transfers. Independently, a separate FLINT adapter selected rows from the original packed matrices for one specialization and verified a nonzero \(576\times576\) determinant in each of the sixteen blocks. Each such minor is a characteristic-zero lower bound equal to the column count. The exact rank, not just its modular estimate, is therefore
\[
9,216\text{ on a minimal active column},\qquad
2,359,296\text{ on the full regular active algebra}.
\]
The second count repeats the minimal module across the 256 matrix columns. The [sealed rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-first-normal-active-rank-20261119/sealed.json) binds the coefficient file, sector data, device binary and all sixteen independent minors. The [portable replay bundle](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-first-normal-active-rank-20261119/packed-inputs-and-replays.tar.zst) contains the original packed inputs and both sets of results.

## Consequences and limits

Every nonzero strict null-flat potential of the form \(p_*\wedge C_{\rm top}\), with \(C_{\rm top}\) transverse and supported on the radical volume, has a nonzero first-normal obstruction. The entire three-form image in the [attaining equivariant quotient](physical-fk-frozen-null-equivariant-split-20261119.md) has exactly that form. Therefore any proposed strict source lift of one of these shifts already fails at the potential level at \(q^2\). Momentum-chart dependence does not help, since a lift on a chart would restrict to the tested first-normal family there. This does not obstruct the genuine split defined only on \(q=0\).

Equivalently, the strict matter map over the normal discrete valuation ring has at least **2,359,296 elementary divisors of exponent one** on the full regular coefficient module. For an injective generic matrix, the first connecting map on its null kernel to its null cokernel has rank precisely the number of exponent-one elementary divisors: a factor \(q^e\) contributes a nonzero first derivative modulo the image only for \(e=1\). The top transverse subspace already injects into that cokernel under this connecting map. The calculation does not count the rest of the exponent-one space, nor determine which lower-radical flat potentials prolong to higher order.

This is a direct thickening obstruction for the frozen strict relation \(\psi=\psi(A_3)\), not a claim about an auxiliary-corrected descendant, an unrestricted common parent, or any uncomputed 77-column rank.

The [complete normal elementary-divisor proof](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) uses right radical multiplication to extend this top-layer obstruction to **every** flat strict null potential. The total exponent-one count is 757,202,944 and no exponent two or higher occurs.
