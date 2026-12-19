# Exact strict matter-potential kernel on the null fibre

19 November 2026. The [all-order ordinary kernel theorem](physical-fk-frozen-ordinary-kernel-factorization-20261119.md) proved that a **polynomial** three-form $A_3$ with zero ordinary four-form and derived gravitino curl must vanish. It did not assert the same after specialization. At the pinned nonzero null momentum $p=e^0+e^1$ there are genuine flat nonzero $A_3$ potentials. This is an analysis of the strict matter-potential readout, not a claim that any of these potentials lift through the frozen source, much less the 77 columns.

Choose the null covector $n=(-e^0+e^1)/2$ with $p\cdot n=1$, and write $P=\slashed p$, $N=\slashed n$. The fixed bracket for $\nabla$ is $2i$ times the active projector $PN/2$ in this chart. It has 16 active Clifford and 16 radical exterior generators. The null algebra is a tensor product as a vector space, with $2^{16}$ independent active Clifford coefficients in each radical word. Use $A_3=p\wedge(C+n\wedge b)$ for a closed three-form, where $C$ is a transverse two-form and $b$ a transverse one-form. This presentation is unique because the two-form representative is chosen with $\iota_{n^\sharp}B=0$.

## Exact reduction at every radical degree

Let $X=\nabla b=X_A+X_R$, split by the complementary spinor projectors $PN/2$ and $NP/2$. Let $Y=T_9(\nabla C)$, where $T_9,W_9$ denote the nine-dimensional transverse Clifford trace and wedge. The two literal matter curls are zero exactly when
$$
X_R=0,\qquad
PY+(I-W_9T_9)X_A=0.
$$
Indeed, with $Z=\nabla(C+n\wedge b)$,
$$
T^2(p\wedge Z)=2\iota_{p^\sharp}Z-2P\,TZ+p\wedge T^2Z.
$$
Applying the literal one-form inverse $15I-WT$ up to its common factor, the transverse radical gravitino is $6(5I-W_9T_9)X_R$. This is invertible because $W_9T_9$ has eigenvalues 0 and 9. Once $X_R=0$, the second condition is equivalent to the remaining transverse gravitino being zero: it is $-3(10I-W_9T_9)$ times the second residual, and the $n$ component vanishes. Together these are precisely $R_\psi=0$. The coefficient replay checks the complete null contraction and the two reductions against the literal $T,W$ operators on 1,440 independent two-form/spinor coordinate inputs.

The first equation says that every radical generator annihilates every coefficient of $b$. Thus $b$ is supported only at radical degree 16. The term $PY$ is the wedge action of the radical derivatives, followed by $T_9$ in the transverse form slots and the identification of radical with active spinor labels by $P$. It raises radical degree by one. Below top obstruction degree it therefore imposes a homogeneous wedge matrix separately on every exterior degree of $C$. At top obstruction degree it can cancel the $X_A$ term from $b$.

## Exact ranks at all exterior degrees

At degree 16 itself the wedge action on $C$ is zero. The second equation reduces to $(I-W_9T_9)X_A=0$ if degree-15 $C$ is absent. Its operator has eigenvalues 1 and -8. Consequently $X_A=0$ and $b=0$ in the pure degree-16 subspace, since the active derivative column contains an invertible generator. The 36 transverse two-form coefficients are arbitrary. This is already a constructive family of $36\cdot2^{16}=2{,}359{,}296$ independent flat $A_3$ potentials. For example, take $C=e^2\wedge e^3$ times the top radical word.

At degree 15 the radical wedge $\Lambda^{15}\to\Lambda^{16}$ identifies the source radical label with an arbitrary active spinor index. The resulting $T_9$ is surjective: $T_9W_9=7I+W_9T_9$ on a transverse one-form, with eigenvalues 7 and 16. The independent replay evaluates its right inverse $W_9(16I-W_9T_9)/112$ on all coordinate inputs. Therefore every degree-16 $b$ has a degree-15 $C$ lift. The compatible $(C_{15},C_{16},b_{16})$ kernel has dimension $477\cdot2^{16}=31{,}260{,}672$.

The remaining highest ranks are exact over the rationals. Write $\delta_d$ for the map $C_d\mapsto PY$ on its radial coefficient alone:

| Radical degree of $C$ | Rows per active coefficient | Columns | Rank | Kernel dimension |
|---|---:|---:|---:|---:|
| 11 | 262,080 | 157,248 | 157,248 | 0 |
| 12 | 80,640 | 65,520 | 61,516 | 4,004 |
| 13 | 17,280 | 20,160 | 15,232 | 4,928 |
| 14 | 2,304 | 4,320 | 2,175 | 2,145 |
| 15 | 144 | 576 | 144 | 432 |
| 16 | 0 | 36 | 0 | 36 |

The [full Cartan replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-null-cartan-exact.json) uses a simultaneous eigenbasis for the four transverse rotation planes. In this basis each vector Clifford factor has its declared Cartan weight and entries in $\{0,\pm1,\pm2\}$ after unit rephasing. The exterior variables carry the dual spinor weights. Every nonzero entry is checked to conserve that weight. The maps are $\operatorname{Spin}(9)$-equivariant, so signed permutations of the four weights in the Weyl group preserve ranks. The calculated dominant blocks give both field ranks and characteristic-zero upper bounds by exact integer kernel lifts when the blocks are not saturated. Reassembling their Weyl orbits checks every full row and column count. A separate XOR decomposition independently reproduces grades 12 through 14; the grade-12 upper proof alone lifts and verifies 4,004 independent right-kernel vectors.

Injectivity at degree 11 implies injectivity at **every lower degree**. The map $\delta$ acts by left exterior multiplication and commutes with right exterior multiplication. If a nonzero degree-$d$ column with $d<11$ vanished under $\delta_d$, choose a nonzero exterior coefficient in one component and multiply on the right by an exterior word of degree $11-d$ disjoint from its support. That coefficient cannot cancel after multiplication by that fixed word. This would give a nonzero degree-11 kernel element, a contradiction. There is no extrapolation from sampled low-degree ranks in this step.

The complete flat matter-potential kernel $\mathcal N_p$ therefore has dimension
$$
(4004+4928+2145+432+36+9)\,2^{16} = \mathbf{757{,}202{,}944}
$$
on the full regular null PBW algebra at the pinned momentum. Here the nine $b_{16}$ parameters each have a degree-15 $C$ lift as above. The [complete dimension receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-null-complete-kernel.json) records every grade, including the exact zeros. These counts refer to the matter-potential target before testing its frozen-source preimage.

On the actual frozen source the corresponding null curvature quotient also has an exact description:
$$
\ker F_{\rm ord}(p) =
\operatorname{im}K_{\rm vec}(p)\ \oplus\
\bigl(\ker h(p)\cap A_3(p)^{-1}\mathcal N_p\bigr).
$$
Indeed zero Riemann at this nonzero momentum gives a unique ordinary vector parameter for the metric gradient. Subtract the verified source vector gauge, which preserves the strict matter potentials. This leaves precisely the stated source preimage. The decomposition does not assert that all flat matter potentials lift from that source.

These are flat **matter potentials**, not propagating modes. The calculation gives an explicit reason the null fibre cannot be inferred by applying the polynomial injectivity theorem after specialization. It does not reopen the already verified frozen rank-76 survivor as a regular off-shell physical completion.

The [normal-thickening continuation](physical-fk-frozen-strict-normal-thickening-bound-20261119.md) bounds how far any nonzero flat matter potential can prolong beyond the exact shell. The strict matter map has a left inverse with normal pole at most \((p^2)^{-10}\) on smooth charts, so a flat lift through order 11 has zero literal matter potential on the reduced shell.

## Receipts

- [Null reduction and socle](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-null-socle.json): SHA-256 36f7164ebdd034be9ca7044061ecdbf49ac0c31e779bfe54f58d7d0cbc733d19.
- [Exact rank upper bounds](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-null-radical-exact.json): SHA-256 161929d9ab3abaa6dc28f66ac1835e0cf958f22b381347dca9dcc4839627a0e5.
- Replays: scripts/fk/check_frozen_flat_a3_null_socle.py, scripts/fk/check_frozen_flat_a3_radical_rank.py and scripts/fk/lift_frozen_flat_a3_radical_rank.py. The modular and upper scripts use scripts/fk/frozen_flat_a3_modrank.c compiled against FLINT.
