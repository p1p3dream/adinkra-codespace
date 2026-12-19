# Coupled-lattice ordered-product gate

**Conclusion.** A modified kinetic Hessian with exactly one original active-simple null wave and a nonzero kinetic first normal is impossible **under the trait hypotheses below**. Direct application to the modified Hessian avoids any assumed factorization through the old selected equation target. Equivariance modulo the equations or quotienting by an unsaturated gauge module is not enough.

Let O be the normal DVR, with residue field split of characteristic zero, and let D:M→N be an even intertwiner of finite free lattices of equal rank (suspend if required). On both lattices suppose the same two odd generators satisfy a²=b²=0 and ab+ba=κδ with κ a nonzero residue scalar. Assume the same complementary active Clifford charges commute with T=ab over O, reduce to the split active algebra Mat_r at null (r=256), and are intertwined by D. Assume the entire source lattice has an automorphism fixing δ and carrying T to κδ−T, and preserving P=ker D₀ at null; for a Spin-equivariant Hessian this is the compact swap. Exact preservation follows from equivariance on the gauge quotient if the latter is actually finite free. No separate preserving arbitrary auxiliary summands is needed.

Suppose the first-normal map P→C=coker D₀ is an isomorphism, and the radicals kill P,C (the latter follows from active simplicity when P,C each are only one active simple). For higher multiplicity the sufficient hypothesis for the proof is T₀P=T₀C=0. Write U=im D₀, H=ker T₀/im T₀ on M₀, V=im(P→H). The divided endomorphism L on H satisfies L²=κL by T²=κδT. It commutes with the active action; the swap normalizes V and sends L to κ−L. For m=dim ker(P→H) and d=rank(C→T₀N₀/T₀U), first-normal compatibility gives
[
 d=\dim((V+LV)/V),\qquad
 \operatorname{rk}(T|N_0)-\operatorname{rk}(T|M_0)=d-m.
]
The first formula follows by applying T to Dj/δ for a lift of x∈P; its reduction corresponds to D₀(Tj/δ mod δ). The second follows from the two fibre short exact sequences.

Set H'=V+LV. It is active- and L-stable and swap-stable. Its L-eigenspaces at 0 and κ are exchanged and each has dimension divisible by r. Thus for n=dim P/r,
[
 (d-m)/r=\dim(H')/r-n\equiv n\pmod 2.
]
In fact |d−m|≤nr, since each of d and m lies between 0 and nr. So n=1 gives precisely ±r, with no sign claim. Even n passes this parity test only; it need not yield a Hessian. No semisimplicity of the *radical* action on entire M₀ or N₀ is required.

## Apply directly to K

Use M=the modified off-shell field space **after genuine gauge quotient** and N=opposite modified field dual. Require a regular free common trait over both signs, the off-shell charge relations and Ward intertwining on this quotient, and compact and opposite Spin transports of the full lattices. Opposite transport must preserve the chosen pair of radical label lines up to nonzero scalars (or exchange them), so the opposite field ordered-product ranks agree. Dual reverses the order up to sign, and ba=−ab at null; rank is unchanged. Thus this target has the same ordered-product rank as the source.

If ker K₀ is one original active simple, square dimensions give dim C=r, and Ward covariance makes the first-normal map P→C an active intertwiner. The physical first-normal bilinear is this map after identifying C≅P_-^* using graded reciprocity and nondegenerate evaluation on the opposite field dual. Specifically im K_+,0=Ann(P_-) by reciprocity and equal ranks. If the physical bilinear is nonzero, the first-normal map is an isomorphism by simplicity. Over the DVR eliminate the unit block; the remaining block is δ times a matrix with invertible constant term, so K automatically is generically invertible with exactly r simple factors. This argument does not assume a generic determinant in advance. The parity formula now contradicts equality of ordered-product ranks. A closure relation only on physical cohomology does not give the needed divided operator on the full regular field. Singular auxiliary elimination or gauges that fail base change can change the modules this theorem concerns.

## Counterexample if the compact swap is omitted

For r=1, take M=O² and
a_M=e12, b_M=δe21; on N=O² take a_N=δe12, b_N=e21. Give the two coordinate vectors opposite parity. Both Clifford laws hold with κ=1; D=diag(δ,1) intertwines. P and C are one-dimensional, the radicals kill them, and the first normal is 1. But both ordered products are diag(δ,0), so ranks at null agree. There is no compact swap automorphism on M: at null a_M has rank one and b_M rank zero, and L on H is diag(1,0) with P the first, swap-unstable eigenspace. Tensoring by a split graded active Clifford simple (with its grading operator on the radical copies) gives the same counterexample to an unconditional swap-free rank lemma at r=256. This construction is not claimed Spin-covariant, nor to model a graded self-adjoint Hessian with the required opposite transport.

No physical replay or claims about existence after adding arbitrary auxiliary waves.
