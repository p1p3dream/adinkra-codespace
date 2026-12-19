# Coupled 320 parent: complete scalar-invariant constraint

Date: 14 November 2026.

## Statement and scope

In the fixed split frame $p(s)=v_1+s w_1$, consider the typed coupled equation

\[
T_{330}(U_4)+P_{320}D U_a=0.
\]

Restrict its source and projected target to the complete **Spin(9)-invariant scalar** sectors enumerated by the certified factor inventory. In the common unit-highest coevaluation coordinates, the equation is a $496\times393$ matrix $M(s)=M_0+sM_1$ over $\mathbb Q(i)[s]$. It has **6,198 nonzero polynomial entries**.

The [complete matrix receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_normalized_scalar_full_v1.json), SHA `068e2f823f8f60b4638c09dbef5153007d530b8758597acd85f95023ca3a68f5`, records a nonzero $393\times393$ minor at $s=1$ after reduction to each of two finite fields:

| Prime | Image of $i$ | Minor determinant at $s=1$ | Rank |
| --- | ---: | ---: | ---: |
| 65,537 | $3^{(p-1)/4}$ | 6,963 | 393 |
| 998,244,353 | $3^{(p-1)/4}$ | 12,982,850 | 393 |

All denominators in those reductions are invertible. A nonzero modular minor implies that the corresponding rational Gaussian polynomial minor is not identically zero. Hence $M(s)$ has full column rank over $\mathbb Q(i)(s)$, and **its kernel over the regular local ring $\mathbb Q(i)[s]_{(s)}$ is zero**. The same full rank appears at $s=2$ over both primes. This is a completed negative theorem for the specified scalar-invariant coupled-parent sector, not for every conceivable source or for 11D irreducibility.

An [independent modular audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_independent_modular_audit_v1.json), SHA `e4d8efcf9758275865f9d124d3888dae1aabe5518073f1a7bbc2b4ba9b72b705`, rebuilds the $s=1$ matrix directly from the 32 band receipts rather than reading the assembled entries. It agrees on every one of the $496\times393$ cells, obtains column rank 393 using a separate column-echelon algorithm, and gives a different nonzero maximal minor with determinant **46,287 modulo 65,537**. A changed cell is detected.

At $s=0$, the rank is **exactly 387** and the special-fibre kernel is **six-dimensional**. The [exact kernel receipt](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_scalar_s0_exact_kernel_v1.json), SHA `d1460e7727e5c3c62b264e9f9d10ed1b68aac5b73bbd9099dd5c6b2ac66a3cf1`, supplies six independent rational Gaussian vectors, with support sizes **11, 7, 7, 6, 6, 1**, and verifies each against all 496 original complex rows. Their free columns have radical degrees 10, 14, 15, 15, 16 and 16; no relation has support below degree eight. These six vectors prove rank at most 387, while the two-prime modular rank proves rank at least 387. None lifts to a nonzero regular solution, because the generic matrix is injective.

The [finite DVR certificate](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_scalar_dvr_valuation_v1.json), SHA `4e123871ccbc85498b072380c957351b3eab4ff6c26a75457442b345081059f3`, resolves their lift depths exactly. The first obstruction has rank four on the six null vectors, leaving two exact first-order jets. The second obstruction has rank one on those two, leaving one exact second-order jet, whose leading source is the single top-degree column 392. Exact source corrections satisfy the full matrix equations through those orders. Modular jet matrices at orders one through four have nullities **6, 8, 9, 9**; combined with the exact jets, these certify the six positive Smith valuations **$(1,1,1,1,2,3)$** and total valuation nine. Thus every special-fibre kernel direction is obstructed by order three at the latest. These are regularity data for this bounded scalar matrix, not a physical-head or irreducibility result.

Equivalently, over the split-null DVR the maximal $393\times393$ minors generate the ideal $(s^9)$ up to a unit. The matrix has 387 unit invariant factors and six positive ones. This is a certified finite regularity statement for the **specified matrix**, not a stopping rule for arbitrary parent constructions.

### Invariant-readout corollary

The conclusion also rules out a Spin(9)-singlet readout from **any** regular solution of this same coupled equation in the full specified source module, even if that solution itself is not invariant. Both null-frame vectors $v_1,w_1$ are fixed by the transverse Spin(9), so the typed operator commutes with that group. In characteristic zero, projection onto the invariant summand commutes with the operator. If $u$ is a regular full-module solution, its invariant projection $u^{\mathrm{inv}}$ is therefore a solution of the complete $496\times393$ invariant block and must be zero. Every Spin(9)-equivariant linear readout into a trivial Spin(9) representation factors through that invariant projection, hence vanishes on $u$.

This is only a singlet-readout corollary in the **same** parent, operator, and regularity category, with the fixed physical $44+84\mid128$ factor used in the 393-line inventory. Non-singlet kernels and readouts remain unclassified. It does not apply to a differently constrained parent, derivative-dressed source or return, or the full 65,536-spectator unconstrained superfield used in the separate generic-nonnull 120-image calculation. The two results concern different source modules and do not conflict.

## Construction and cross-checks

The [393-source/496-target line index](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_band_index_v1.json) exhausts scalar-invariant factor pairings in each radical degree. The [active diagonal](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_active_diagonal_v1.json) comes from all physical FK factor blocks. The wedge and first-$s$ contraction bands from degrees zero through four use explicit invariant scalar vectors and normalized source scales. Degrees five through sixteen use exact lowered radical modules, weightwise Gram inverses, sparse Clebsch couplings, and full physical-tensor reconstruction. The [first 220 columns](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_normalized_scalar_first220_v1.json) were sealed separately before the upper-degree join.

The finite stopping bound here is structural, not extrapolated from zero computations. The radical Fock space is the exterior algebra of a 16-dimensional spinor, so its degrees are exactly 0 through 16. The certified external-physical and radical character decompositions list every irreducible factor and multiplicity; matching equal irreps gives exactly the 393 invariant source lines and 496 invariant target lines. In the fixed typed operator, the covariant derivative has only an active term at equal radical degree, a radical-wedge term from degree $k$ to $k+1$, and an $s$-linear contraction from $k$ to $k-1$. The projected 320 map adds no radical-degree change. Thus the 17 diagonal and 32 adjacent bands of this matrix exhaust this **specified** scalar-invariant construction. This is not a completeness claim for other parents or momentum-dependent source/return operators.

As an independent upper-band check, [Hodge transport](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_hodge_upper_scalar_bands_v1.json) and the direct factorized construction agree on the support and modular rank of **nine** bands from degrees twelve through sixteen. The [exact comparison audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_hodge_upper_audit_v1.json), SHA `89075cb34ab43791326d28c3db29ee4e76d4497c683567597c2e076fb9dfac7c`, establishes rational diagonal equivalence on all **576 nonzero entries**, accounting for primitive versus unit-highest basis scales, and detects a changed coefficient.

The [complete Hodge consistency audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_hodge_all_bands_audit_v1.json), SHA `1841e75fa97351b8eb3f197d7f4c814072a15c1213e25191cea974d488612db4`, extends that comparison to **all 17 complementary offdiagonal-band pairs**, including the middle degree. All **2,860** nonzero entries have matching supports and exact diagonal basis equivalence; every paired modular rank agrees. This checks both halves of the assembled matrix against the independently certified Hodge action, but is not a second construction of the whole operator.

The [chain-integrity audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_scalar_chain_audit_v1.json), SHA `00af99f6b26106d277130b6144dd00936b339ac5dadde1029867bdbe71512e40`, verifies all **47** required receipts and **644** recorded input hashes. This checks provenance and file integrity, not the mathematical correctness of the producer code.

The archived degree-two finite scalar section was withdrawn after an exact diagonal-image correction. The [correction and repaired leading gates](direct-splitting-coupled-vector-320-degree2-kernel-correction-20261114.md) remain in force. The full-rank theorem above does not rely on that false section.

## What remains open

This theorem only addresses the chosen coupled 320 operator in its Spin(9)-scalar invariant sector and regular dependence on $s$. It does not classify non-scalar source channels, derivative-mixing enlargements, alternative parent representations, or gauge-compatible quotients. Nor does it prove a direct supercharge-invariant splitting or the off-shell supergravity formulation. The intrinsic $\widehat F$ readout and odd-16 closure are unnecessary to exclude a nonzero source in this scalar sector, but remain relevant for broader parent constructions and the direct physical-head program.
