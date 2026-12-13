# Coefficient-universal full sixth repair in the chosen marked frame

This is a full 256×256 source/operator result, not a full sixth physical measurement. The exact Rust executor reconstructs the five candidate matrix channels I,K,Ω,J,U, checks
$$
 K^2=7I-6K+(5/11)Ω-(5/26)J+U
$$
in every cell, and executes the paired-bilinear, signed inverse and polar controls over each basis generator separately. All 528 unordered raw label pairs and all 256² cells are checked for each basis direction at leading and next fixed-lift order. The even and charge tables are coefficient-universal: insert arbitrary exact rational coefficients into the stated basis. No measurement is performed by the binary. Output tables distinguish source forward, inverse orientation and paired opposite phase, and list the next constant-lift order, not an unknown actual seventh term. The optional channel duals read independent exact even projections and the four divided charge projections; ordinary scalar lies in the charge kernel.

## Actual symbols and lower terms

Let † denote the **baseline** signed opposite adjoint in the matched normalized frame, before the scalar beta Gram (S=1+18δ+174δ²+g_3δ³+g_4δ⁴+g_5δ⁵+g_6δ⁶+\cdots). Define (N=(M_+^\dagger)^{-1}S) and (E=M_--N). Do not include S again if the chosen endpoint adjoint already incorporates it. The regular plus/minus reconstructed maps have common scalar (a=1+9δ+(93/2)δ²+a_3δ³+\cdots), with (a_4=674), and trace-free parts (T_{j,\pm}) starting at order three. The paired lower reconstructions have (T_3=K/7,T_4=9K/7). Keep (T_5) symbolic except for coefficients with independent receipts; Ω in T5 is zero. No assumption that this defines any unmarked historical frame is made.

Let (d_j=[δ^j](a²-S)) and (e_3=d_3, e_4=d_4-9d_3, e_5=d_5-9d_4+(69/2)d_3, e_6=d_6-9d_5+(69/2)d_4+(108-a_3)d_3). For j=3,4,5,
$$
 E_j=e_j I+T_{j,-}+T_{j,+}^\dagger .
$$
The two coefficients [δ]S/a² and [δ²]S/a² vanish by the actual lower repair, and ([δ³]S/a²=g_3-2a_3-837). Hence the complete, not just invariant, coefficient is
$$
 E_6=e_6I+T_{6,-}+T_{6,+}^\dagger
       +(g_3-2a_3-837)K/7 -K²/49 .
$$
In a paired even-axis sixth matrix (a_6I+b_6K+c_6Ω+d_6^{(J)}J+f_6U), the five resulting coefficients are
$$
 (e_6-1/7, 2b_6+(g_3-2a_3-837)/7+6/49, 2c_6-5/539, 2d_6^{(J)}+5/1274, 2f_6-1/49).
$$
The symbols d_j and d6^(J) are distinct. The actual bound c6=0 already leaves the nonzero invariant coefficient −5/539, ruling out strict equality under scalar Gram continuation, irrespective of the unmeasured channels. Wrong signs or omissions of the K² term necessarily change at least its Ω trace dual and the corresponding signed charge contraction. The lower b5 coefficient drops out of E6 because [δ]S/a²=0, but it does **not** drop out of the proper E5 primitive. Binding b5 numerically requires a signed receipt; this package does not set it from a prior support file or from another projection.

## Integral homotopy, reversal, polar identity

Write (D(M)=(q'M-Mq)/δ), and (mathcal E(M)=\left(\begin{smallmatrix}M&D(M)\\0&M\end{smallmatrix}\right)), with curved pencils Q,Q' of the same scalar curvature. Once actual I,P,T are regular, the labels share the same normal and the null marked maps are reciprocal, E is divisible by δ. Direct multiplication gives
$$
 \mathcal E(M_-)-\mathcal E(N)
 = Q' H(E/δ)+H(E/δ)Q,
 \qquad H(Z)=\begin{pmatrix}0&Z\\0&0\end{pmatrix}.
$$
This proves a regular difference homotopy without numerically evaluating E6 (indeed without choosing a truncation if exact regular maps are available). For a concrete constant-lift sixth primitive, first subtract the **full curved boundaries** of (delta^{j-1}E_j) for j=3,4,5, including all higher label-jet terms, then subtract (H(δ^5E_6)). One cannot drop E5 merely because b5 drops out of E6. The residual even error is O(δ⁷) and the divided upper error only O(δ⁶), unless a seventh error/commutator is specifically bound. This is not a strict divided sixth equality.

For each basis R of E6, the constant-lift forward divided coefficients are (δ^5[q_0,R]+δ^6q_{\beta,1}R). Inverse boundary direction is not opposite momentum: (E^{rev}=-M_-^{-1} E N^{-1}), with inverse first units both −9. The reverse divided coefficients are (−δ^5[q_0,R]+δ^6(18[q_0,R]+R q_{\beta,1})). At the opposite momentum of either directed edge, the paired reference argument has g⁻¹ phases +i radical, −i active; the reversed lower block compensates the radical phase, yielding the common −i for the projected charge in this paired convention. Thus a polarized pair carries −1. These signs and the wrong-side/omitted first connection controls are checked numerically on the source matrices. The polar identity is (q'_iC_j+C_jq_i+q'_jC_i+C_iq_j=\{q'_i,q'_j\}R-R\{q_i,q_j\}) for (C_i=q'_iR-Rq_i), with its scalar curvature term, not an assumed flat nonnull bracket.

## What Ward-cyclic is, and is not, established

Assume exact local signed Ward charges at each endpoint with the specified scalar Gram. Then formal reciprocal representative N obeys the exact directed upper sign (D_-(N)=-N D_+(M_+)^\dagger N), using the moved-endpoint dagger convention consistently. This follows by adjointing the divided numerator and inverse-whiskering. It is an assertion about the **constructed** reciprocal representative, not about the uncorrected actual pair. A separately supplied actual L must first satisfy (δL=q'M-Mq) with the same physical labels; the old support tables bind particular projected primitives, not an unidentified actual full sixth upper matrix. Strict cyclic L would additionally require (L_-(M_-)=-N L_+(M_+)^\dagger N) in the reciprocal pairing frame and strict even reciprocity. The nonzero Ω even defect already denies the latter.

An alternative even Gram pulled back from the left by the actual pair always fixes even reciprocity by definition. It does not automatically satisfy the beta Ward equation. With arrow beta→alpha and (q_\alpha M=M q_\beta+δL), its Ward defect is exactly
$$
 -δ\{B_\alpha(L_+x,M_-y)+(-1)^{|x|}B_\alpha(M_+x,L_-y)\}.
$$
Thus the independent signed L identity is what would make that moving Gram a genuine Ward Gram. Ill-specified local q adjoints, an unverified exact signed (P T I) coordinate adapter, or an individually chosen historical minus retract cannot be replaced by the tautological curved boundary. The outstanding numerical inputs for a concrete marked repair are exact untraced (E_6) projections (c6 already zero), the signed b5/other E5 coefficients not yet bound, and the actual endpoint Ward/label maps if one means historical choices rather than the stipulated reconstruction. The full source supports and duals suffice to reconstruct a linear combination once those coefficients are supplied, not to manufacture their values.

Within this restricted triangular two-term model regular upper-only primitives are unique for a fixed even difference because δ is regular. Even morphisms modulo such homotopy are precisely null active intertwiners; on the single split active simple the even endomorphism Hom is scalar, and fixing the unit marking fixes that class. If only the divided leading charge is observed, its kernel on the five matrix directions is the scalar identity (the four trace-free directions are independent in the signed double-commutator dual). Neither fact computes general higher coherent homotopies, a global action, or Ward pairing on a different lattice presentation.

Rebuild cargo build --release --offline; executable takes JHAT_CHECKED, THIRD_KHAT, OMEGA_NATIVE, U_CLIFFORD, GAMMA, RECEIPT. Every input SHA is checked internally. No physical evaluator or earlier physical measurement replay.

## Independent dual replay

The controls binary reads only the generated tables. It verifies exact 5×5 identity of the even dual; forward charge pairing diag(0,1,1,1,1) and its negative on reverse; and all 102,848 nonzero paired-phase rows. The inherited opposite-square vector is [−1/7, 6/49, −5/539, 5/1274, −1/49]; the replay independently detects omission or sign reversal of each channel. Rebuild/run cargo run --release --offline --bin controls from this scratch. Lower b5 will bind to the independent decision under the fifth-even-K companion when available; its value is intentionally not needed to seal the sixth coefficient formula.

The table payloads are stored as deterministic gzip files under tables/. Decompress into a scratch directory before running controls; the tables manifest binds the original uncompressed bytes.
