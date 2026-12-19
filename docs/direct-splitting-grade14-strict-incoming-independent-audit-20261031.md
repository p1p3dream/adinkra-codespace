# Strict grade-14 incoming radical coefficient: independent audit

This audits the split generic-null DVR carrier `I''_L=Fhat L(V⊗C_sigma)`, with `C_sigma=ker M_sigma∩ker N_old`, and the corrected receipt `results/direct_splitting_grade14_strict_incoming_radical_20261031/receipt.json` (SHA-256 `a7f5dc9192255b2a3303b13c2fd24fd0d3818969032c51be04fa94569fef0e5d`). It concerns the specified strict vector parent, not an unrestricted prepotential theorem.

The vector source `X4−X2` lies in `V⊗C_sigma` for either sign branch: its exact transverse `N_old` row is `[1,1,0]`, and the active `M_sigma` row is `[1,1,−33/7]`. Its `L(0)` image has a nonzero high-envelope `N=2` projection. The pinned old `Fhat` has nonzero overlap on that envelope, so its filtered image has a unit leading coefficient in the old odd-16 image lattice and is primitive there. Because the strict image is a sublattice of that old image, the same element is primitive in the strict intrinsic fiber.

The incoming contraction pairs the external source spinor `alpha` with the **old dual D label `alpha`**, then transports that label by the signed charge-dual permutation `T`. The metric `H` already lowers an internal tensor index in `source_channels`; applying it again to the external contraction is incorrect. The saved source Lie checks, `T` intertwining checks, and equivariance of `L` make the summed 16-spinor contraction a Spin(9) scalar. It has radical PBW degree three.

The complete scalar14 invariant basis has dimension 14. The saved exact identity `(N−3)b=0` and rank 13 of `N−3` modulo two primes give a one-dimensional `N=3` scalar line spanned by `b`. Thus the four independently replayed mixed-variance coordinates determine the entire contracted leading scalar, not only four sampled entries:

| Physical coordinate | Incoming raw numerator | `b` coordinate |
| --- | ---: | ---: |
| `(137,44,128)` | `−5,693,276,160` | `48` |
| `(136,44,129)` | `+5,693,276,160` | `−48` |
| `(136,45,128)` | `+5,693,276,160` | `−48` |
| `(129,127,128)` | `−5,693,276,160` | `48` |

The common raw ratio is `−118,609,920`. Dividing by the same `130·192²=4,792,320` operator/Fock normalization used for scalar retention gives a raw right-wedge coefficient `−99/4` relative to `b`. The actual right radical action has one additional minus: for radical-first PBW `x=r_I t_J` with `|I|=2` and odd `t_J`, `Q_d(x)=−alpha(x)d=+x d=−r_I r_d t_J` at the top exterior degree. Therefore the **actual incoming coefficient is `+99/4 b`**. The retained strict scalar is `Y=(99/8)b` at leading order, so the coefficient into its intrinsic scalar line is **`+2`**.

The scalar `Y` has a unit coefficient in the old primitive scalar image lattice and is therefore primitive in the strict scalar image as well. The nonzero `+2` incoming action on the exhibited primitive odd-16 class cannot be canceled by choosing another basis or adding positive-valuation generators: a quotient map to the physical module must kill each incoming radical image, including this one. The calculation consequently excludes a physical `44+84|128` quotient of this strict carrier over the stated DVR, for either source-sign branch, assuming the bound `Fhat` and right-charge intertwining conventions. It does not classify the remaining image lattice, prove a complement or off-shell formulation, or exclude another parent or source construction.
