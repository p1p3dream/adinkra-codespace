# Sharp first-order release test for a Bianchi-closed nonnull four-form

19 November 2026. Require the ordinary Bianchi identity \(p\wedge G_4=0\). For the [four first-order Clifford relation channels](physical-fk-selected-null-right-charge-presentation-20261119.md), ask which can remain homogeneous while a nonzero regular nonnull four-form exists. There are exactly two inclusion-minimal ways to release the constraints:

| Released channels | Retained homogeneous channels | Total dimension of released relation channels |
|---|---|---:|
| \(\mathbb S_0,\mathbb S_1,\mathbb S_3\) | \(\mathbb S_4\) | **3,872** |
| \(\mathbb S_3,\mathbb S_4\) | \(\mathbb S_0,\mathbb S_1\) | **8,800** |

A superspace correction that keeps \(\mathbb S_3\) unchanged cannot produce such a four-form. If \(\mathbb S_4\) is kept, **neither** small relation can be kept. Both successful choices have literal exact nonnull witnesses. This is a classification of the **retained homogeneous first-order constraints** with the ordinary Bianchi identity. It is not a count of independent auxiliary fields, an off-shell closure theorem, or a construction of the original frozen \(F,K\).

## Timelike Clifford test with the Bianchi identity built in

At the normalized timelike point, the central Clifford algebra acts on the \(65,536\)-dimensional exterior Fock model of sixteen creators and sixteen contractions. The ordinary Bianchi condition says that \(G_4=p\wedge A_3^\perp\), with \(A_3^\perp\) an ordinary spatial three-form. The calculation uses precisely these 120 form coordinates, not the unrestricted 330-component four-form. The literal timelike bracket pairs opposite Cartan charges. Its phases are fixed by the pinned Clifford fixture and normalized to oscillator coefficients \(\pm1\), a nonzero constant change of normalization of the timelike point. All even and odd Fock coordinates are allowed.

On four-form spinors the operator \(WT\), Clifford trace followed by insertion, has eigenvalues \(32,21,12,5,0\) in \(\mathbb S_0,\ldots,\mathbb S_4\). The row bank uses the corresponding integer spectral projector for each separately retained relation. Its first-order derivative is applied by the actual creation and contraction on the sixteen Fock slots. The device streams these sparse rows into a fixed linear row compression over each prime and performs exact resident field elimination. A compressed full column rank is a deterministic lower-bound certificate; no probabilistic assumption is needed. The two large-channel control outputs also match independent CPU assembly byte for byte.

## The four weights that suffice for a nonnull exclusion

The stabilizer of timelike momentum is of type \(D_5\). Every irreducible weight set contains one of the four minimal dominant weights in its weight/root lattice coset. To see this, if an occupied weight \(\mu\) has \((\mu,\alpha)\ge2\) for a root \(\alpha\), lower once along its root string. This strictly decreases the squared norm. At termination all \(|\mu_i\pm\mu_j|\le1\). The integral possibilities are zero and a signed vector unit. The half-integral possibilities are the two half-spin Weyl orbits. In doubled coordinates the four probes are
\[
 (0,0,0,0,0),\quad(2,0,0,0,0),\quad
 (1,1,1,1,1),\quad(1,1,1,1,-1).
\]
The basis is the full weight space in each probe, with respective dimensions 11,680, 8,872, 8,250 and 8,250. A nonzero representation in the integral root lattice that is not a singlet also contains a root: in the same reduction to zero, the weight just before the final step is a root. The additional doubled root probe \((2,2,0,0,0)\) has dimension 6,664.

| Retained relation | Rank at zero | Rank at vector unit | Rank at the two half-spin weights | Rank at the additional root |
|---|---:|---:|---:|---:|
| \(\mathbb S_3\) alone | 11,680 | 8,872 | 8,250; 8,250 | Not needed |
| \(\mathbb S_4\) alone | 11,678 | 8,872 | 8,250; 8,250 | 6,664 |
| \(\mathbb S_4,\mathbb S_0\) | 11,680 | Already full for \(\mathbb S_4\) | Already full for \(\mathbb S_4\) | Not needed |
| \(\mathbb S_4,\mathbb S_1\) | 11,680 | Already full for \(\mathbb S_4\) | Already full for \(\mathbb S_4\) | Not needed |

Each number holds in both recorded split fields, 257 and 509. Full column rank at any good prime proves full column rank over characteristic zero. The ranks show that retaining \(\mathbb S_3\) alone already suffices for exclusion, whereas the only possible kernel for \(\mathbb S_4\) consists of at most two invariant singlets.

## Exact attaining witnesses

**Retain only \(\mathbb S_4\).** The invariant closed three-form oscillator combinations have 240 signed nonzero terms in Fock degree 2 and 240 in Fock degree 14, respectively. The second is the complementary oscillator expression using the bracket dual, not a reused residue vector. The literal integer replay gives zero in \(\mathbb S_4\) for each. Their distinct degrees give two independent vectors, so they exhaust the possible kernel. Each has 1,200 nonzero projected entries in each small relation and 13,440 in \(\mathbb S_3\). The derivative output from degrees 2 and 14 lies in disjoint Fock degrees; neither small relation can be retained by a cancellation between the two. Per minimal Clifford module the full timelike closed kernel has dimension **2**, or **131,072** in the regular Clifford algebra.

**Retain \(\mathbb S_0,\mathbb S_1\).** A single actual closed basis vector at doubled weight \((6,6,6,0,0)\), of form mask 43 and Fock mask 831, has zero projection to both small relations. All 32 charge actions were included, of which sixteen are nonzero Fock actions. Each large relation gives 120 nonzero literal residual rows on this same witness. This is a characteristic-zero check of integer coefficients, not inference from a favourable prime.

The classification is now exhaustive: a permitted nonzero branch must release \(\mathbb S_3\). If it keeps \(\mathbb S_4\), it must release both small relations; otherwise it contains the second minimal release. Conversely both witnesses persist when more relations are released.

## Exact ordinary gauge quotient of the changed four-form comparison system

For a successful release set \(J\), let \(C_J\) be the regular polynomial three-form source constrained by \(\Pi_{\bar J}D(p\wedge A)=0\). Define \(F_J(A)=p\wedge A\), and define the ordinary gauge map \(K_J(B)=p\wedge B\) into \(C_J\). The constraint is invariant because \(p\wedge K_J(B)=0\). The ordinary polynomial exterior Koszul complex gives
\[
                 \ker F_J = \operatorname{im} K_J
      \quad\hbox{and}\quad
                 C_J/\operatorname{im}K_J
          \simeq \{G:p\wedge G=0,\ \Pi_{\bar J}D G=0\}.
\]
This is coefficientwise in the regular PBW algebra. The standard two-stage gauge-for-gauge maps are unchanged. It is an exact \(F,K\) quotient for this **changed, constrained four-form comparison system**, not a replacement for the frozen metric, three-form and gravitino source.

The timelike tests settle regular polynomial nonexistence or existence, not just a numerical fibre. The equations are homogeneous and Lorentz covariant. Over the algebraic closure, every nonnull point is a Lorentz transform and scalar dilation of the tested point, with the corresponding Clifford rescaling. The kernel ranks are therefore constant on that open set. A nonzero timelike closed solution implies a nonzero solution in the central fraction field; clearing denominators in the homogeneous equations gives a regular polynomial solution. Ordinary Koszul exactness supplies a regular polynomial potential for that solution without a momentum inverse. Conversely a rank-zero nonnull kernel cannot contain any nonzero regular polynomial curvature. These arguments do not show that a given on-shell state lifts flat through \(p^2=0\) after a large-channel release, or establish the remaining ordinary gauge arrows of the full frozen problem.

[Literal operands, basis witnesses and sealed two-prime ranks](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-selected-closed-fourform-channel-gate-20261119/).
