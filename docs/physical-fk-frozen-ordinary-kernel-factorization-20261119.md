# Exact off-shell ordinary kernel for the frozen strict extraction

The [finite saturated kernel presentation](physical-fk-frozen-ordinary-saturated-kernel-20261120.md) now makes the implicit kernel explicit by an exact spectral-projector formula and a bounded central saturation. It also proves that neither kernel is a regular right-PBW direct summand.

19 November 2026. The source is the matched $H_{320}\oplus\Psi$ with the literal Eq. (25) metric and the strict three-form potential. The gravitino is the fixed projection of $\nabla A_3$, with no independent spinor connection. The ordinary curvature map is $F_{\rm ord}=(\mathsf R,G_4,R_\psi)$. Neither hook is imposed. The result concerns polynomial operator columns over formal momentum, not the kernel after specialization to a null fibre.

## The matter potential cannot shift at any polynomial order

Write $E=p\wedge$, and let $W,T$ be Clifford wedge and trace. The literal extraction gives
$$
T^2\nabla A_3=-\tfrac14 T^2W^2\psi,\qquad
T^2W^2\big|_{\Lambda^1 S}=144I+36WT.
$$
Thus the two matter curls, with this relation between the potentials, are a single map
$$
A_3\longmapsto \big(E A_3,\ E\psi(A_3)\big).
$$
It is injective on the entire ordered polynomial operator algebra. No source ansatz or regularity bound on derivative order is needed.

First specialize to $p=e^0$. Closure of $A_3$ under $E$ then gives $A_3=e^0\wedge B$ with $B$ a spatial two-form. If $E\psi=0$, then $\psi=e^0\epsilon$. Let $\Pi$ project the spatial vector-spinor onto its spatial gamma-traceless part, $\Pi_{ij}=\delta_{ij}-\Gamma_i\Gamma_j/10$. The two traces of $\nabla(e^0\wedge B)$ give $-2\Gamma^0 \Pi Y$ after projection, where
$$
Y_i=\sum_{j=1}^{10}\Gamma_j\nabla B_{ji}.
$$
The spatial part of $WT(e^0\epsilon)$ is pure gamma trace, and $\Pi$ commutes with $\Gamma^0$. The literal potential relation therefore requires $\Pi Y=0$. The same identities were checked on all 1,440 spatial two-form/spinor columns and all 352 one-form/spinor columns of the pinned gamma convention.

In this timelike chart the transported derivative bracket is $iI_{32}$. After a common nonzero scalar rescaling the derivatives act as Hermitian Clifford generators $q_a$ with $\{q_a,q_b\}=2\delta_{ab}$ on the faithful complex Fock module $\mathcal S$ of dimension $2^{16}$. The rescaling does not affect a kernel. Define
$$
J_{jk}=\tfrac18 q^{\mathsf T}\Gamma_j\Gamma_k q,\qquad
L_{jk}e_k=e_j,\quad L_{jk}e_j=-e_k ,
$$
where $L_{jk}$ acts on the two-form indices. The commutator of $J_{jk}$ with the generator $q_s$ is the fundamental spin action $\Gamma_j\Gamma_k/2$, so the $J$ realize $\mathfrak{spin}(10)$ on $\mathcal S$. The positive spatial Hermitian norm gives the exact operator identity
$$
10\,(\Pi Y)^\dagger(\Pi Y)
 = 512I+48\sum_{j<k} L_{jk}J_{jk}.
$$
Here $\Pi Y$ denotes the operator from spatial $B$ to the projected spatial vector-spinor. To see the reduction, $10Y^\dagger Y$ minus the gamma-trace Gram operator is $10(\Pi Y)^\dagger(\Pi Y)$. The first term has a factor $q^{\mathsf T}\Gamma_j\Gamma_k q$ on each common form slot; the trace term has the product of two gamma bivectors. The four-gamma part of that product is symmetric and trace-free and so drops out after Clifford normal ordering. The [integer replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-timelike-gram.json) checks all 2,025 entries of this Gram matrix as ordered Clifford polynomials.

On each irreducible Fock summand of highest weight $\lambda$, the lowest possible eigenvalue of $\sum L_{jk}J_{jk}$ is bounded below by $-(\lambda_1+\lambda_2)$. Indeed, the two-form representation is the adjoint of highest weight $\vartheta=e_1+e_2$, and the operator equals $(C_{\vartheta}+C_\lambda-C_{\rm total})/2$. Every dominant highest weight in the tensor product is at most $\vartheta+\lambda$ in dominance order, and the quadratic Casimir is increasing in that order with the roots normalized to length squared two. The choice of a maximal isotropic half-spin subspace identifies $\mathcal S$ with its exterior algebra. Its vacuum has zero $\mathfrak{spin}(10)$ Cartan weight, since the half-spin weights sum to zero. Of its sixteen one-particle weights $(\pm 1,\ldots,\pm 1)/2$ of fixed chirality, only four contribute positively to the sum of the first two coordinates, each by one. Thus $\lambda_1+\lambda_2\le4$. It follows that
$$
(\Pi Y)^\dagger(\Pi Y)\succeq 32 I
$$
and $B=0$. The faithful simple Clifford module proves the same injectivity for left multiplication on the regular Clifford algebra.

With the exterior words as PBW basis, both matter curls are matrices over $\mathbf Q(i)[p_0,\ldots,p_{10}]$. Full column rank at $e^0$ implies full column rank over the central fraction field. The polynomial domain is torsion-free, so the two curls vanish identically on a polynomial column only if $A_3=0$, hence $\psi=0$. Rank may drop on a null or origin fibre; that specialization is not covered by this argument. The proof does not claim a polynomial inverse for the nonzero-curvature image.

## The ordinary curvature kernel is an exact direct sum

Let $F_{\rm pot}=(h,A_3)$ on the same frozen source, and let $K_{\rm vec}$ be the already verified eleven ordinary vector directions. It induces the full literal symmetric metric gradient, preserves the strict $A_3$, and acts trivially on $\psi$.

For a polynomial potential $h$ with $\mathsf R(h)=0$, solve the gradient equation coefficientwise in the ordered PBW basis. In the localization at $p_a$, set $\xi_a=h_{aa}/(2p_a)$ and $\xi_b=(h_{ab}-p_b\xi_a)/p_a$. The $R_{abac}$ equations give $h_{bc}=p_b\xi_c+p_c\xi_b$. The solution is unique in the fraction field, so the chart solutions agree. Their intersection is the polynomial ring: an irreducible denominator would have to divide powers of every independent momentum variable. Thus $\xi$ is polynomial. Subtracting $K_{\rm vec}\xi$ sets the metric itself to zero. This subtraction preserves the matter potentials. The matter result above gives the exact decomposition
$$
\ker F_{\rm ord}=\operatorname{im}K_{\rm vec}\ \oplus\ \ker F_{\rm pot},
\qquad
\ker F_{\rm ord}/\operatorname{im}K_{\rm vec}\simeq\ker(h,A_3).
$$
The sum is direct because the metric gradient is injective on vector parameters. This identifies the higher-order quotient as precisely the shifts invisible to the potentials, strengthening the earlier lower bounds. It does not yet give generators or an exact dimension of their source kernel.

In particular every ordinary curvature-preserving regular polynomial source variation has **zero** three-form and gravitino potential variations. Neither missing ordinary matter gauge arrow can come from such a variation, even at higher derivative order or after a nonzero polynomial dressing, as long as the frozen strict relation $\psi=\psi(A_3)$ is retained. This does not invalidate the independent ordinary component gauge complex, nor rule out a changed source with independent matter connection.

## The same kernel for polynomial solutions of the ordinary Euler equations

On a nonnull chart, the [independently verified component complex](physical-fk-ordinary-component-curvature-quotient-20261119.md) has zero Euler cohomology: its Euler kernel is exactly the literal metric, form and spinor gauge image. This statement applies coefficientwise in the PBW word basis after a momentum specialization. A frozen regular polynomial source operator satisfying all three ordinary Euler equations identically therefore has zero ordinary curvatures on the open nonnull locus, hence identically as a polynomial. Conversely the three ordinary Euler operators are contractions of the corresponding curvature operators. Thus the kernel of the coupled ordinary Euler operator, acting on these frozen polynomial source columns, is the same direct sum above. In particular it has no nonzero ordinary curvature class. This does not assert absence of physical null-fibre modes or deny solutions obtained by imposing equations on fields instead of requiring an operator identity on a free source.

## Replay

    root=results/fk_eq40_20261031
    python3 scripts/fk/check_frozen_flat_a3_injectivity.py \
      "$root/physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json" \
      /tmp/frozen-flat-A3-timelike-gram.json

The certificate SHA-256 is 809c652cc7a9f3a961cf36fbaa39634c773b014b6fafb2846aa233b609ba9e89.

The [specialized null calculation](physical-fk-frozen-null-flat-matter-kernel-20261119.md) gives explicit flat potentials and exact top-grade ranks. It shows that the null exception is real, rather than just a limitation of the timelike proof.
