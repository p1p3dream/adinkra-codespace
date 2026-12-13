# Cyclic reduced transition on a curve

Use a common regular δ-adic curve chart, with δ a nonzerodivisor (not necessarily a parameter on a tangent curve), and two copies of the minimal complex with differential δI. All formulas below are for the *chosen reduced homotopy representatives*. They are not identities for archival full inclusion, transition, and projection maps.

Let q be an odd endomorphism of the physical ranked family on a chart, with q²≡c mod δ; c is the oriented scalar half-bracket for the label under consideration. On the two-term parity-shifted sum write
$$
 A=(c-q^2)/\delta,qquad
 \mathcal Q=\begin{pmatrix}q&A\\\delta&-q\end{pmatrix}.
$$
Then A commutes with q and Q²=cI. This matrix is a convenient curved pencil encoding the unique divided correction; it is not an extra strict charge on the original field lattice. For a linear combination of labels take q and c of that combination, with A quadratic in labels. The fixed lower-left δ is not linear in labels; polarization applies to A and the bracket equations, not to the entire pencil.

## Transition and composition

For M even and invertible, suppose q'M≡Mq mod δ. The unique divided transition is L=(q'M−Mq)/δ, an odd map on physical parity labels. Direct multiplication gives
$$
 \mathcal Q'\begin{pmatrix}M&L\\0&M\end{pmatrix}
 =\begin{pmatrix}M&L\\0&M\end{pmatrix}\mathcal Q
$$
if the same scalar c is used on the two charts (or the charge label is transported to that same scalar law). The upper-right relation is A'M=MA−q'L−Lq. Indeed δ(q'L+Lq)=q'^2 M−M q², with the two middle terms cancelling. The two remaining blocks are the same divided relation or automatic. In common physical frames M=I this is q'=q+δL and A'=A−qL−Lq−δL²; the sign of the δL² term is negative. For three charts the divided defect satisfies L_31=M_32 L_21+L_32 M_21 whenever M_31=M_32 M_21; if the M maps are only specified up to homotopy this strict formula does not prove a cocycle for their preferred representatives.

## Opposite cyclic sign

Use a nondegenerate even reciprocal opposite pairing and define the superadjoint by
\(B_+(f x,z)=(-1)^{|f||x|}B_+(x,f^\dagger z)\), inserting chart pairings if f changes charts. Then (fg)^†=(-1)^{|f||g|}g^†f^†. For Ward-compatible representatives choose q_-=-q_+^† and q'_-=-q'_+^†. The scalar curvatures satisfy c_-=-c_+ for fixed opposite charge labels and the same δ. Then (q_+²)^†=−(q_+^†)², so A_-=-A_+^†. For an even reciprocal transport M_-=(M_+^†)⁻¹, take the adjoint of the plus transition: multiply L_+^†=(M_+^†q_+'{}^†−q_+^†M_+^†)/δ by M_- on both sides to get (q_+'{}^†M_-−M_-q_+^†)/δ. Therefore
$$
 \boxed{L_-=-M_-L_+^\dagger M_-,\quad M_+=I\Rightarrow L_-=-L_+^\dagger.}
$$
This is a relation for homotopies interchanging the two reciprocal opposite chart descriptions in the same listed direction. Reversing the chart direction replaces the transition by its inverse and reverses the sign when M=I; that is a different comparison. The A formula independently checks the sign: for M=I the opposite anticommuting terms transform using the additional Koszul minus from transposing two odd operators, so A'_- agrees with −A'_+^†.

## Scope and failure modes

The dividing map is unique once q,q',M are fixed, but their lifts are not unique. A literal archived P T I can fix a different even M, can agree with an identification only modulo δ, or can carry a representative not satisfying exact opposite adjointness. Choosing the opposite q and q' by the adjoint gives cyclic representatives when the fixed null Ward data agree; it does not certify that the archived projection/inclusion made that choice. For example q_- can be altered by δ times an odd endomorphism without changing null charges; then L_- can change by any difference of such alterations. No cyclicity can therefore be inferred from the null overlap alone. Noncollinearity does not enter the matrix identity: it enters only through the actual q lifts, common pairings, and existence of a regular shared frame on the curve. The calculation does not establish those for a particular archived noncollinear overlap, nor equivariant gluing of a global action. No prior test repeated.
