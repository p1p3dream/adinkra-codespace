# A moving gauge repairs the W65 nonnull character, but not its constant return

29 November 2026.

The [fixed W65 raw character obstruction](physical-fk-full32-lorentz-boost-gates-20261129.md) can be bypassed at the representation level by changing the auxiliary gauge presentation. Retaining the **intrinsic old raw Lorentz fields**, a minimum within the declared character class needs 19,282 additional even and 32 additional odd gauge directions at timelike momentum. There is a complex polynomial moving gauge realization of these ranks on the nonnull set. It leaves the W65 timelike quotient and its actual shared Gram witness available at the reference fibre. It still cannot lift the constant raw return and does not construct a global kinetic, strict action of the charges, real form of the new gauge, or physical null spectrum.

## Exact completion of the raw representations

Let \(Q_{\rm W65}\) be the known little-group quotient, with real multiplicity \(1_-\oplus10_-\oplus54_+\) and the exact timelike forms and arrows on both parities. Complexify the Lorentz algebra to \(B_5\), restricting its representations to the little group \(D_5\) at \(p=e_0\). Keep the old raw module
\[
 H_B=\operatorname{Sym}^2 V^*\oplus\Lambda^3 V^*,\qquad
 H_F=V^*\otimes S
\]
as an actual Lorentz direct summand in each parity. The doubled \(B_5\) highest weights of these summands are \(0, (4,0,0,0,0), (2,2,2,0,0)\) in the even sector and \((1,1,1,1,1), (3,1,1,1,1)\) in the odd one, with dimensions \(1,65,165\) and \(32,320\). Their ordinary timelike gauge ranks are 56 and 32.

The preceding \(B_5\) virtual expansion of the raw W65 inventory already includes those ordinary gauge characters at the timelike point. Subtract the old **raw** representations from that expansion. The result is the virtual auxiliary quotient character, since the old ordinary gauge cancels from both expressions. Split it into its positive and negative parts, \(A^+-A^-\), in the irreducible \(B_5\) basis. Put \(A^+\) in raw auxiliary fields and require the added auxiliary gauge image at the timelike point to have little-group character \(\operatorname{Res} A^-\).

There are the three fixed-raw deficits \(13{,}650,5{,}005,462\) in the even sector. Preserving the actual old raw three-form direct summand adds a deficit of 165, and preserving the old raw vector-spinor adds an odd deficit of 32. These terms cannot be omitted by subtracting just the old physical little-group types. The exact ranks are:

| Sector | Auxiliary gauge | All timelike gauge | Raw fields | Actual timelike quotient |
|---|---:|---:|---:|---:|
| Even | 19,282 | 19,338 | 2,149,258 | 2,129,920 |
| Odd | 32 | 64 | 2,129,984 | 2,129,920 |

This is minimum **among completions in which both the raw auxiliary character and the added gauge image character are restrictions of actual nonnegative \(B_5\) representations**. Uniqueness of the \(B_5\) character expansion then means that every other positive/negative solution adds the same representation to both. This is not a minimum over arbitrary little-group gauge bundles or arbitrary field inventories. The occurrence and all the signed cross-Gram data on the W65 quotient itself are not changed by this character operation.

## The gauge image can actually move polynomially off shell

The weights above are not merely a virtual cancellation. Over the complex numbers, \(\operatorname{Res}A^+\) contains \(\operatorname{Res}A^-\): their difference is precisely the actual auxiliary part of the W65 timelike quotient after subtracting the old embedded little-group subspace. Choose a subspace \(G_*\subset A^+\) with this restriction character and an invariant complement at \(p=e_0\). Both can also be made stable under the complex boost interchanging \(e_0\) and \(-e_0\). To see this, this boost normalizes \(D_5\) and has finite order up to its central square. On paired isotypic spaces for conjugate types one chooses the required subspace on one side and transports it to the other; multiplicities in restrictions of \(B_5\) representations agree on each pair. On a fixed type the normalizer acts on the multiplicity space by a finite-order operator up to scalar, so the required dimension can be selected in an eigenbasis. The complementary selections follow the same rule. This argument is over the complex group and does not claim real auxiliary gauge data.

Let \(P_*\) be the corresponding idempotent on \(A^+\). On the complex unit quadric \(q(p)=-1\), transport \(P_*\) by the \(B_5\) action to an idempotent \(P(p)\). This is a regular equivariant map on the homogeneous affine quadric: the stabilizer fixes \(P_*\), so its regular orbit map descends through the homogeneous-space quotient. Stability under the normalizer makes \(P(-p)=P(p)\). The polynomial coordinate ring of the affine quadric is the ambient ring modulo \(q+1\). Choose an equivariant polynomial representative of \(P\): restriction on any sufficiently large finite degree subspace is an equivariant map of completely reducible complex representations, and thus lifts the invariant map. Averaging with the sign-flipped representative gives only even degrees.

If the maximum degree is \(2D\), homogenize each degree-\(2j\) term by \((-q)^{D-j}\). The resulting actual polynomial gauge generator \(P_{\rm pol}:A^+\to A^+\) has
\[
 P_{\rm pol}^2=(-q)^D P_{\rm pol}.
\]
At every nonnull momentum its image has the transported rank, since rescaling to the unit quadric gives the idempotent up to the stated nonzero scalar. Use its image in the auxiliary field, together with the literal independent ordinary gauge on \(H\). The parameter relations may be displayed as the alternating maps \(P_{\rm pol}\), \((-q)^DI-P_{\rm pol}\); compositions are zero and this is exact off \(q=0\). No completeness or rank at the null divisor follows. In particular a polynomial kernel at a null point cannot be silently identified with the specialized image of these gauge columns.

At the reference timelike fibre there is an equivariant quotient isomorphism to the existing W65 quotient, preserving the intrinsic old summands after their ordinary gauges. Its already constructed invariant pairing and literal cross arrows can be transported at that fibre. This is not a construction of their polynomial Lorentz continuation.

## The repaired gauge budget is still far below the constant-return requirement

The earlier boost-rank inequality uses only the actual moving gauge rank and the polarized Clifford identity. For constant raw \(B\) it requires \(g_B\ge n/2\), where \(n=2{,}129{,}920\) and hence \(n/2=1{,}064{,}960\). The repaired rank \(g_B=19{,}338\) does not come close. If raw \(B\) is allowed to vary, the same test for a detecting charge pair requires the sum of the ranks of its two projected raw derivatives to be at least
\[
 n/2-g_B=1{,}045{,}622.
\]
Thus a low-rank representation repair does not produce a regular continuation of the existing uniform line in its raw return convention. This is a joint field/gauge representation result and a necessary boost budget, not a prescription to add enough more gauges or run a full matrix solve. Any continuation would still require a compatible real form, action, charge and gauge identities, and a separate null wave-spectrum test. The [finite strict null obstruction](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md) remains independent of this timelike repair.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-raw-character-repair-exact.json) subtracts the actual old \(B_5\) summands from the sealed raw character, lists both nonnegative auxiliary characters, and checks the rank and dimension budgets. The polynomial moving-gauge existence statement is the homogeneous-quadric argument, not a computed dense projector.
