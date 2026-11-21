# Exact generic rank and cokernel of the frozen metric map

19 November 2026. Scope: the unchanged typed \(H_{320}\oplus\Psi\) source, literal Eq. (25) metric and ordinary Riemann curvature. No hook, matter descendant or physical equations are imposed. This is a full-operator result, not a first-jet or null-fibre calculation.

## The ordinary metric image is not full off shell

At \(p=e^0\), ordinary Riemann curvature detects exactly the spatial symmetric metric \(h_{ij}\), \(1\leq i,j\leq 10\). The 320 free coordinates in the typed source are its ten spatial spinors; the time spinor is fixed by the gamma trace. The time spinor does not occur in the spatial metric. Up to a common nonzero coefficient, with normalized Hermitian derivative generators \(\{q_a,q_b\}=2\delta_{ab}\), the frame contribution is
\[
 (M H)_{ij}=q^{\mathsf T}\Gamma_i H_j+q^{\mathsf T}\Gamma_j H_i.
\]
The independent scale is spatial trace only. The [coefficient replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-metric-Casimir-rank.json) recovers every spatial entry of all 320 literal columns, including the normalization factor \(i/16\) before rescaling the derivatives.

Use the Frobenius inner product on symmetric metrics and set \((Lh)_j=\sum_i \Gamma_i q\,h_{ij}\), with the source time spinor restored by the typed constraint. This is half of \(M^\dagger\) in the free spatial frame coordinates. The spatial gamma matrices are symmetric at this real timelike reference point. Contracting the generators gives the exact positive operator on the target
\[
 G=ML=64 I+8\sum_{i<j} L^{\mathrm{sym}}_{ij}J_{ij},
 \qquad
 J_{ij}=\tfrac18 q^{\mathsf T}\Gamma_i\Gamma_j q ,
\]
where \(L^{\mathrm{sym}}_{ij}\) is the usual simultaneous vector rotation of both symmetric indices. The replay compares all 3,025 ordered Clifford entries of this identity. The trace has eigenvalue 64, so adding the independent scale cannot fill a traceless deficit.

## Exact 4,290-dimensional deficit

On the minimal \(2^{16}\)-dimensional Clifford module, take a half-spin polarization of the 32 derivative generators. The Fock space is the exterior algebra of one 16-dimensional half-spin representation of \(\operatorname{Spin}(10)\); its vacuum character has zero Cartan weight. In orthonormal coordinates its weights come from sums of distinct weights \((\pm\tfrac12,\ldots,\pm\tfrac12)\) of fixed chirality. Only eight generators have positive first weight coordinate. The maximum possible first coordinate is therefore 4, attained at exactly one Fock state, of weight \(4e_1\). This is a highest-weight vector: a positive root raising the first coordinate is impossible, and raising without changing it would require another weight with first coordinate 4.

The traceless symmetric metric has highest weight \(2e_1\). On an irreducible total summand of weight \(\nu\) in its tensor product with a Fock irreducible of weight \(\lambda\), the rotation coupling is \((C_{2e_1}+C_\lambda-C_\nu)/2\). Casimir strictly increases in dominant weight order. The top tensor weight \(2e_1+\lambda\) therefore gives the unique minimum of that coupling, \(-2\lambda_1\), within this product. Consequently \(G\) is singular only for the single Cartan product \(6e_1\) from the unique \(4e_1\) Fock summand; it occurs once. The cokernel is the space of harmonic sextics in ten variables, of dimension
\[
 \binom{15}{6}-\binom{13}{4}=4{,}290.
\]
This is a \(\operatorname{Spin}(10)\) little-group representation, not the 11D Lorentz torsion representation with the same dimension. A direct missing direction takes \(h=(e_1+i e_2)^{\otimes 2}\) times a nonzero Fock vacuum killed by the isotropic rows of \((\Gamma_1+i\Gamma_2)q\). The exact replay exhibits 16 disjoint generator pairs for that vacuum and checks all row cancellations.

## Actual image and a section on that image

The exact spectrum, obtained by Weyl folding the full exterior character and its tensor product with the 54 traceless metric coordinates, has one zero and 30 distinct positive eigenvalues. Both chiral polarizations give the same spectrum. For its positive eigenvalue set \(S\), define
\[
 P_0(x)=\prod_{s\in S}(1-x/s),\qquad
 U(x)=\frac{1-P_0(x)}{x}.
\]
Both are finite polynomials, and the exact rational coefficients are archived. The full compatible spatial metric image at \(e^0\) is \(\ker P_0(G)\); \(L U(G)\) is an actual section on that image with \(M L U(G)=I-P_0(G)\). This is a formula in the normalized derivatives on the reference timelike fibre, not a polynomial section across the null cone.

| Generic ordinary metric quantity | Exact rank or dimension |
|---|---:|
| Curvature target on one simple Clifford module | 3,604,480 |
| Image on one simple module | **3,600,190** |
| Cokernel on one simple module | **4,290** |
| Riemann curvature rank on the regular PBW module | **235,942,051,840** |
| Weyl curvature rank on the regular PBW module | **231,647,084,544** |
| Metric potential rank on the regular PBW module | **283,186,692,096** |

The explicit curvature trace check gives \(W_{0i0j}=\frac89(h_{ij}-\frac1{10}\delta_{ij}\operatorname{tr}h)\) at \(p=e^0\). Weyl thus removes only the trace from this curvature image and has the same missing traceless harmonic sextic. Each regular Clifford module has \(2^{16}\) copies of the minimal one. The exact ordinary vector lift supplies all eleven additional temporal metric directions in the timelike chart, which accounts for the potential rank. Lorentz covariance and nonzero rescaling of the momentum preserve this rank on the open timelike set. With ordered PBW coefficients the matrix is polynomial in momentum. The exact timelike upper bound thus extends to the central fraction field by vanishing of the larger minors, and the reference rank supplies the matching lower bound.

The [strict ordinary kernel factorization](physical-fk-frozen-ordinary-kernel-factorization-20261119.md) identifies the full ordinary curvature kernel modulo the known vector gauge with the joint invisible kernel of \((h,A_3)\). The new metric rank improves the generic lower bound on this joint kernel to **386,828,206,080**: the three-form can add at most \(165\cdot2^{32}\) rows. The actual combined rank remains to be determined. The calculation does not exclude the known coupled massless curvature lift and does not supply the missing two-form or spinor gauge arrows.

## The matter image at fixed metric has its own exact capacity deficit

On the same timelike fibre the strict pair of ordinary matter curls detects the entire three-form potential. Thus the joint ordinary curvature rank equals the metric curvature rank plus the strict \(A_3\) rank at zero ordinary metric curvature. Known vector gauges preserve \(A_3\), so they can be removed before counting either rank. In the timelike chart \(A_3\) restricts to \(\Lambda^2 V_{10}\oplus\Lambda^3 V_{10}\), and the free frame coordinates restrict to \(V_{10}\otimes(S^+\oplus S^-)\).

The [exact conditioned character calculation](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-metric-conditioned-A3-capacity.json) splits the minimal Fock module by parity. For output parity \(i\), the typed frame uses \(F_{1-i}\) and the scalar uses \(F_i\): the frame terms of the literal \(A_3\) symbol have odd derivative order and the scale terms have even order. The vector gauge has character \((1+V_{10})\otimes F_i\). After subtracting this and the **actual** metric image, each matter multiplicity is bounded by the corresponding conditioned source multiplicity. The harmonic-sextic metric deficit belongs to even parity and is correctly restored to its source kernel count.

The even matter block misses at least **281,019** dimensions per minimal module, in eleven highest-weight sectors. For example, it has no conditioned source copy for the target weights \((3,3,3,0,0)\) and \((5,1,1,0,0)\), of dimensions 70,070 and 42,120 respectively. There is no additional multiplicity deficit in the odd block. The conditioned \(A_3\) rank is at most **10,532,421** per minimal module. Therefore the generic joint ordinary curvature rank on the regular PBW module is at most **926,194,794,496**, and the ordinary curvature-invisible kernel modulo vector gauge has dimension at least **405,245,067,264**. These are sharper bounds than the unconditional row-count estimate. No saturation is claimed: attaining the upper bound requires the literal \(A_3\) highest-weight differential in all relevant sectors, not just its character.

## First literal conditioned three-form ranks

**Historical staging, superseded for mixed frame/scale ranks.** The corrected typed scalar normalization and replays appear below. The metric Gram calculation and character capacities above are unchanged.

The actual timelike Clifford representation uses all 32 normalized derivative generators, with 16 creation and 16 contraction operators. The evaluator applies the certified ordered \(D^3H\), \(pDH\), and \(D^2\Psi\) coefficients in the same Gaussian finite field as the metric, including their relative normalization. The target is resolved by the five commuting Cartan rotations; nonzero output outside the input weight is rejected before elimination. Matter rank at fixed curvature is the joint rank minus the exact metric rank, without first dropping either matter potential band.

All 68 initial Cartan matrices were evaluated at primes 257 and 509. The CUDA batch and separate eliminator agreed on all 66 nonempty matrices at both primes, including all metric ranks known from the Casimir proof. The other two matrices have no source columns. In 65 cases a nonzero minor meets the representation upper bound. Three cases fall one below that bound. For those, both embeddings of \(i\) at five additional split primes reconstruct the full characteristic-zero matrices: the exact spin basis has coefficients in the Gaussian units and opposite-weight pairing 16. A proved coefficient bound and the common denominator \(2^3 16^3\) make the centered lifts unique. Fraction-free elimination over the Gaussian integers establishes exact ranks \(43,24,4\) in doubled weights \((6,6,0,0,0)\), \((8,4,0,0,0)\), and \((10,2,0,0,0)\), respectively. The reconstructed matrices also agree cell by cell with both original GPU inputs.

The exact Cartan ranks give highest-weight multiplicities by the Weyl denominator identity, using a sector only when every required Cartan rank is known. This proves that the strict three-form misses the **entire 12,870-dimensional \((5,1,0,0,0)\) representation** at fixed metric, even though the character-only bound allowed a copy. It also certifies **7,486,170** independent conditioned \(A_3\) directions on one minimal module. The improved conditioned rank interval is **7,486,170 to 10,519,551**. Including the exact metric, the generic joint ordinary curvature rank on the regular PBW module is **726,555,688,960 to 925,351,346,176**. Neither endpoint is asserted to be the complete joint rank.

The [GPU and highest-weight seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-first68-GPU.json) and [exact Gaussian replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-extra-exact.json) bind the literal input hashes. The compressed staged matrices are `timelike-literal-first68-staged-matrices.tar.gz` in the same results directory.

In the eight-column weight \((10,2,0,0,0)\) witness, the \(A_3\) row is exactly \(-49{,}992\) times the sum of the first four metric rows in the archived normalization. It therefore vanishes when the metric vanishes, independently of the other rows or elimination order.

The next 27 Cartan sectors bring verification to [95 of 135 staged sectors](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-first95-GPU.json), with **91 exact** and four two-prime ranks below the character bound. This raises the certified conditioned rank lower bound to **9,404,376**; the upper bound remains **10,519,551**. The larger CUDA batch handles up to 512 rows per block. Its extended row-factor path returned the independently known rank of a 300-by-264 control at both primes, with zero synchronization and memory errors. All 93 nonempty literal matrices also match the separate solver at both primes.

The four sub-capacity sectors are now [closed over characteristic zero](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-medium-exact.json). The exact reconstructed ranks are 454, 233, 178 and 69, agreeing with both device primes. For these larger matrices an exact integer rank is taken after restriction of scalars: the rational matrix \(\begin{pmatrix}\Re A&-\Im A\\ \Im A&\Re A\end{pmatrix}\) has twice the rank over \(\mathbf Q(i)\). Independent small controls matched the earlier Gaussian fraction-free elimination. All **95 staged Cartan sectors are now exact**, giving **88** exact conditioned highest-weight sectors, including the excluded representation. The current conditioned rank interval is **9,668,782 to 10,519,551**. The remaining 40 larger Cartan sectors have not been included; literal staging has begun on the first ten.

## Corrected typed scalar normalization

The larger rank replay exposed a convention mismatch. The archived binary coefficients use \(\Psi_{\rm legacy}=(11i/2)\Psi_{\rm metric}\), as specified by the exact PBW source implementation. The original timelike stager treated the two as the same field. Only the scalar columns of the matter panel change; metric rows, frame columns and the representation capacities do not. The old mixed rank receipts are retained for audit, not used as evidence for the actual typed operator. The spectral metric result, ordinary gauge module, fixed-family physical verdict and canonical cubic production are independent of this issue.

In the diagnostic 9,491-by-13,694 matrix, the wrongly normalized input gave rank 9,206 over both device primes, one above the established ceiling. Transposition and row/column permutations returned the same rank, isolating the problem from ordering in the GPU elimination. Removing the 70 scale columns gave rank 9,187 over both primes. This is a control rather than a change of source: at \(p=e^0\) the certified temporal vector gauge has a nonzero scale leg and preserves both ordinary curvatures, so the actual mixed image equals its frame-only image on this chart.

All [first 95 corrected blocks](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-v2-first95-GPU.json) have exact ranks. The rechecked lower bound from these blocks alone is **9,663,997** conditioned directions. The corrected ranks strengthen the actual highest-weight deficit to **17,655** beyond the character bound: one copy each of dimensions 12,870, 4,125 and 660. The original 12,870-dimensional exclusion had no scale columns and its exact row identity is unchanged. The resulting conditioned-rank upper bound is **10,514,766** before more blocks are joined.

The normalized operator-bank compiler builds a reusable bank of fermionic words, checks the Cartan shift of every coefficient, and lets Stonkbot assemble each large matrix on-device before the exact tensor-core elimination. This removes the dense matrix upload from the large-block replay.

### Full corrected Cartan coverage

All **135** Cartan sectors have now been evaluated at both device primes; both primes return the same ranks in all 40 larger blocks. The [corrected rank interval](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-v2-streamed-rank-interval.json) derives a lower bound by summing across complete Weyl orbits and tightens the upper bound using the independently certified missing sets of highest weights. For **115** sectors the bounds meet. Twenty still require characteristic-zero upper witnesses, so the full joint rank is not claimed exact.

| Corrected generic quantity | Lower bound | Upper bound |
|---|---:|---:|
| Strict \(A_3\) at fixed metric, one minimal module | **10,502,369** | **10,514,766** |
| Joint ordinary curvature on the regular PBW module | **924,225,306,624** | **925,037,756,416** |

The specific over-cap matrix now gives **9,187** at each prime, agreeing with the independent frame-only control. A separate corrected bank test compares every staged matrix byte with independently corrected dense residues at both primes. On the largest block, 22,740 by 32,542, the bank input is 3,982,906 bytes instead of 1,480,010,160 dense residue bytes, over 371 times smaller. Device stage plus solve took about 6.15 and 6.95 seconds after setup. The [large-block receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-v2-bank40-GPU.json) binds both authenticated device inputs for every sector. The reproducible bank archive shares the constant operator data once per prime rather than storing 80 duplicate banks.

## Exact characteristic-zero result

The earlier 20 open Cartan ranks had just two maximal weights in dominance order: doubled \((6,2,2,0,0)\) and \((6,2,2,2,0)\). Their corrected typed matrices were reconstructed over \(\mathbf Q(i)\) using both embeddings of \(i\) at five split primes, with the same proven integer coefficient cap and fixed denominator. Multiplication of rows and columns by Gaussian units makes both matrices real; the corresponding exact integer ranks are **765 of 808 rows** and **515 of 545 rows**.

There is a separate upper certificate which does not depend on a large exact rank calculation. The [integer left annihilators](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-v2-dominant-exact-left-annihilators.json) contain 43 and 30 independent rows, respectively. Their independence is checked on the designated free row positions, and their products with the literal matrices are exactly zero. The authenticated CUDA ranks provide the matching lower bounds. The [independent replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-v2-dominant-independent-upper-verified.json) does not rerun characteristic-zero elimination.

Weyl inversion on those maximal weights excludes one copy each of the **4,312**- and **8,085**-dimensional representations, a total of 12,397 additional directions. Their characters account for every remaining weight deficit. The old prime-field lower bounds then meet the new characteristic-zero upper bounds at all outstanding weights. The [full exact rank seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-literal-Cartan-v2-full-exact-rank.json) proves exactness for **all 135 Cartan ranks**.

| Literal frozen strict map, generic nonnull | Exact rank or dimension |
|---|---:|
| \(A_3\) rank at fixed metric, one minimal Clifford module | **10,502,369** |
| Joint ordinary curvature rank, one minimal module | **14,102,559** |
| Joint ordinary curvature rank, regular PBW module | **924,225,306,624** |
| Source curvature kernel modulo ordinary vector gauge, regular PBW module | **407,214,555,136** |
| Cokernel in the independent ordinary component curvature target, regular PBW module | **1,201,783,504,896** |

The [complete character certificate](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-complete-ordinary-image-quotient-characters.json) records the exact Spin(10) multiplicities of the joint image, the invisible source quotient and the independent component target cokernel, in both parities. The last two are different spaces. The cokernel in the independent component curvature target is also not the missing 77-component ordinary gauge module: the former concerns curvatures after gauge, the latter concerns lifting gauge variations themselves. The joint rank and source kernel count use the prior proof that \((dA_3,d\psi(A_3))\) detects all \(A_3\) on the nonnull chart. The result does not compute an origin-supported module or replace the massless physical quotient.

### What a fully surjective extension would require

The ordinary target has \(55+120+320=495\) independent off-shell curvature components, and the ordinary potential map has 88 gauge directions. The unchanged source supplies only the eleven vector directions in the latter. If a changed free source retains the old extraction **and** is required to reach all the independent curvatures and all their gauge directions, then it must reach all \(495+88=583\) ordinary potential components. This follows by subtracting a reachable gauge variation from any potential with a prescribed curvature.

Each added ordinary unconstrained component contributes 32,768 input states to each parity of a minimal timelike Clifford module, irrespective of the declared parity of that component. The old even image has rank 6,893,599; the old odd image has rank 7,208,960. Subtracting the existing eleven vector gauges on each parity, the [exact capacity check](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-timelike-exact-minimum-full-ordinary-extension.json) gives a necessary **285 new free components** for full independent off-shell curvature reachability, or **362** if all conventional gauge directions must also lift. These counts are necessary under the stated retention and reachability assumptions. They are not an existence result or a lower bound for a formulation with a constrained target, a replacement of the old extraction, or only massless data.

For the full-curvature and all-gauge case, the [sharp generic extension theorem](physical-fk-frozen-generic-ordinary-tower-minimum-20261120.md) supersedes the dimension-only lower bound: the full characters force at least 550, and the polynomial spinor trace with the literal form gauge-for-gauge tower forces 582, which the known changed-source construction attains.
