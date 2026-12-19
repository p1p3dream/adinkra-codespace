# P05: Shared positive metric excluded on the two-zero-core vanishing-slot chart

In \((1,1)\) at rank three, if **both** original restricted cores vanish and one physical outer slot is zero, the shared \(J\) cannot be positive definite. Only inertia \((2+,1-)\) remains in this specified chart. Both-nonzero slots and a partner with \(t=1,2\) are not excluded by this argument.

Suppose \(A=0\). The prior vanishing-slot proof forces aligned nonzero middle readout \(m\), the other slot \(D\) to have rank two, and \(m\) to belong to its source row span. In particular \(d_*=D(\ker m)\) is a nonzero line. On **each** side, the pure first outer channel lies in the actual graph kernel, and its three-dimensional top image carries \(X/4\). The simultaneous cross equation with the middle channel on \(\ker m\) forces \(d_*\) into the orthogonal complement of that three-dimensional image. If the common \(X=J^{-1}\) is positive definite, both first-group inverse forms \(F_L,F_R\), each of inertia \((3,1)\), are negative on \(d_*\).

The common coframe gives the opposite conclusion. Every vector in \(d_*\) has the form \((p A_0+q B_0)\eta\), where \(\eta\) is the same homogeneous two-coordinate line in both graph copies after transporting the right line by the pinned middle map. For \(H=F_L+4F_R\), the two-by-two form on \((p,q)\) is
\[
 \begin{pmatrix}
 \eta^\dagger A_0^\dagger H A_0\eta & \eta^\dagger A_0^\dagger H B_0\eta\\
 \eta^\dagger B_0^\dagger H A_0\eta & \eta^\dagger B_0^\dagger H B_0\eta
 \end{pmatrix}.
\]
It is positive definite for every nonzero \(\eta\). The checker proves positivity of each diagonal coefficient form, and of the determinant on the homogeneous Bloch sphere. In coordinates \(u=|\eta_0|^2+|\eta_1|^2\), \(x=2\Re(\bar\eta_0\eta_1)\), \(y=2\Im(\bar\eta_0\eta_1)\), \(z=|\eta_0|^2-|\eta_1|^2\), the determinant is quadratic. Subtracting the exact multiplier \(-6341/25\) times \(x^2+y^2+z^2-u^2\) leaves a positive definite quadratic form, certified by its four leading minors. This includes infinity. Therefore \(H\) is positive on \(d_*\), contradicting negativity in both components.

For \(D=0\) the corresponding second-group certificate uses \(H=F_L+F_R/4\) and multiplier \(-6341/400\), with the same conclusion. This is an obstruction from both literal partner metric equations using one signature, not two separately fitted metrics. No \(t=1,2\) or synthetic metric case was run.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_t0_shared_slot_sign.py) · [Receipt and positivity minors](p05_doublet_carrier_rank3_t0_shared_slot_sign-20261202.json).
