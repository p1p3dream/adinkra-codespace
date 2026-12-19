# P05: Spin(4) character alternatives for the balanced pure-time quotient

The [balanced image-only gamma quotient](p05_doublet_carrier_image_quotient-20261202.md) removes the dimension mismatch. This check tests whether its odd character can be paired with the actual metric-restricted \(D\)-generated even subspace in a little-group equivariant eight-charge Clifford module. It does not fit a new Gram or any missing charge brackets.

Use Spin(4) dimension labels \((a,b)\) and abbreviate
\[
 v=(2,2),\quad t=(3,1)+(1,3),\quad L=(2,1)+(1,2),\quad
 M=(3,2)+(2,3),\quad N=(4,1)+(1,4).
\]
The two oscillator parities have characters \(E=4+v\) and \(O=2L\). The fixed old even character is \(8+6v+2t\). The compressed active slot is \(21L+12M+4N\); the opposite dual has the same compact character. Including the actual old odd quotient gives
\[
 \chi_{\rm odd}=56L+26M+8N.
\]

## The actual \(D\)-generated module

The 278-dimensional \(W\) is the quotient of charge tensor old fermion by the metric-input mixed tuple relations, dual to the actual computed tuple kernel. The checker constructs the compact spin and vector-spinor actions on the pinned old quotient. All six generators preserve that tuple kernel. Exact simultaneous weights of the two Cartan rotations, with exact ranks of the restricted relation map, give
\[
 \chi_W=40+14t+34v+2(3,3).
\]
This is the character of the realized \(D\)-generated span, not a guess based on its dimension.

If both displayed coordinate factors of \(X=W\oplus W^*\) are required invariant and paired by the off-diagonal evaluation, then the second is forced to be the dual of \(W\). Since compact irreps here are self-dual as complex representations, this choice doubles the character of \(X\) and hence of the entire even quotient. The odd quotient is also a double. In \(\mathbf F_2[x,y]\), the Spin(4) representation ring modulo two, the oscillator relations then give \(xy A=xy B=0\). Thus both multiplicity characters are doubles. Their total dimension 75 is odd, a contradiction.

The two-factor display of the algebraic Hessian alone does **not** impose that compact action. The first generated \(W\) must be invariant for a covariant lift. If its form is invariant and nondegenerate, its orthogonal complement is invariant and need not be the particular displayed isotropic factor. Its character is not forced to be the dual of \(W\).

## All admissible complement characters

Write \(x=(2,1), y=(1,2)\), so \(v=xy\) and \(L=x+y\). For the multiplicity characters \(A,B\),
\[
 2L A+(4+v)B=\chi_{\rm odd}.
\]
Positivity of \(vB\) restricts \(B\) to the two spinor types: these are the only irreps whose product by \(v\) can reach one of the target types with both highest-weight labels positive. The right side is divisible by \(x+y\), while \(4+xy\) is coprime to \(x+y\), so those two multiplicities must agree. Modulo two both are even. Hence all possibilities are
\[
 B=2cL,\qquad A=(15-4c)\mathbf1+(9-c)v+4t,\qquad c=0,1,2,3.
\]
Subtract the old even character and \(\chi_W\) from \(EA+OB\). With \(d=(3,3)\) and \(u=(2,4)+(4,2)\), the required 278-dimensional complement is:

| \(c\) | Required complement | Character verdict |
| ---: | --- | --- |
| 0 | \(21+9t+19v+7d+4u\) | Nonnegative |
| 1 | \(12+12t+19v+6d+4u\) | Nonnegative |
| 2 | \(3+15t+19v+5d+4u\) | Nonnegative |
| 3 | \(-6+18t+19v+4d+4u\) | Excluded |

These are necessary character choices, not charge or action witnesses.

## The saved numerical pairing cannot be covariant on the actual \(W\)

There is an independent obstruction for the **saved** Hermitian form. The actual induced generator \(J_{12}\) on \(W\) gives
\[
 (J_{12}^{\dagger}G+GJ_{12})_{0,20}=8
\]
in the pinned zero-based tuple quotient. Thus the saved form is not compact invariant, irrespective of which character is assigned to the complement. A covariant pairing on an enlarged module would restrict invariantly to \(W\), so a complement cannot fix this cell while keeping the saved \(D\) and \(G\). This does not contradict the prior purely algebraic pure-time checks.

In summary, the duplicated compact action is excluded by character parity, the actual saved pairing is excluded by a literal compact Ward cell, and three different complement characters survive the character-only screen. No Gram refit, active-square fit, or tilt test was performed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_gate.py) · [Exact receipt](p05_doublet_carrier_spin4_gate-20261202.json).
