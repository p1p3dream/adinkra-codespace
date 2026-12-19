# Frozen scalar14 primitive sign gate

This gate determines one sign in the actual primitive operator, not a physical socle, image lattice, or irreducibility theorem.

Inputs are the sealed q/N compression, even physical/Fock join, and literal primitive degree16 scalar. In the recorded scalar basis the candidate q=+6 vector is
`w[1,2,4,12,13]=(216,-216,1,-216,-18)`.
The device checks all 14 eigenvector equations. Its partner is P w, with P acting negatively on the two last coefficients. The previously proved anticommutator, parity commutator and square identity imply A w = a P w with a exactly +660 or -660.

Keep the third index at physical A84 index0 (global44). The saved covariant coefficients already include the BFF tensor-evaluation minus sign. Raise and transport the first two indices using U=J^-1 G^-1=InvNum I18/(192*18), then form U C U^T with ordinary transpose, not Hermitian conjugation. The third index is unchanged. Independently form both w and P w slices and check all 65536 parity relations.

At the first nonzero BB and FF output coordinates, gather the complete literal primitive sum
`sum x[R,T] Weyl(T)[i,i'] Weyl(R)[j,j'] slice[i',j']`.
The operator normalization is A=raw/256. Both coordinates must give the same sign against 256*660 times the partner slice. All nonzero primitive terms have exactly eight indices in each half. For an output state, the input is output XOR (ann XOR cre); evaluate the forward word at that input. A separately ordered direct word replay checks every contributing row word.

GPU integer arithmetic only. Matrix contractions have explicit pre-product bounds. Primitive products and sums use signed two-limb128 arithmetic, with an absolute-sum bound below2^127 before acceptance. Before gather, n<2^20, |x|<2^17, each Weyl word magnitude at most2^8 and maxSlice at most2^61 imply total absolute sum below2^114. No floating point or modular-zero inference. Preserve failures. Four modes: normal, memcheck, synccheck, replay. Bind all sources, receipts and payloads. No output may alias an input.

The single-amplitude conclusion uses the complete scalar14 invariant-space certificate, exact q spectrum and actual primitive identities. Two coordinates are independent numerical controls, not an unsupported extrapolation from sampled rank.
