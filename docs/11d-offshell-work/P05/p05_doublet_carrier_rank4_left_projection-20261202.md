# A left-normal equation that cuts a known H component

For the regular fixed c=0, original (2,2), TN-free neither-pure branch, there is a symbolic necessary equation in the left coordinates alone. On (x=(1,x_1,x_2,x_3)) it is the vanishing of a named 152-square determinant over (mathbb Q(i)(x_1,x_2,x_3)), with profile denominators cleared below. The equation accounts for all projective right normals. It is nonzero at the left projection of the second exact H witness in receipt dce315a1. Consequently, the admissible locus on the two-dimensional H component through that witness has dimension at most one. This is not a bound for other components or a solution of the determinant's zero locus.

## Cleared minors and the old pivot factors

Use the literal profile matrices (M_k) with columns in side-then-slot order and (F_k=det M_k). For each recorded pair of adjugate rows (h_0,h_1), construct (E=operatorname{diag}(h_0,h_1)J), the two graph stacks (G_0,G_1), and (T=[G_0;G_1]), with the right slots reversed. In four successive columns take the contributions to (Y_0,Y_1) from (a_0h_0,-C_0,a_1h_1,-C_1), where (a_i) is the indicated amplitude column and (C_i) uses the raw middle pair ((-n_{i,3},n_{i,2})). Read the twelve cleared rows on each column from
[
 Q^#=operatorname{adj}(T)(Y_1-Y_0),quad
 O^#=G_0Q^#_0+det(T)Y_0 .
]
The first four rows read the common TN quotient of (O^#); the next eight contract the physical slots of ([Q^#_0;Q^#_1]J) against the two normal profiles. The generator (g_j) is the indicated four-square minor of this 12-by-4 matrix. The code and receipt fix the generator and row order.

On a regular candidate these minors vanish: the four common scales give a nonzero kernel of the twelve rows before clearing. This argument does not impose separate scales on the two middle generators. It also does not saturate a residue fibre by the old cofactor, deviation or amplitude-block pivots.

* A nonzero adjugate row agrees projectively with the literal response line. Rescaling the two lines changes the generators and four scales by units; no minor vanishing condition changes. If a chosen adjugate row is zero, two rows of (T) vanish and the corresponding entire cleared matrix is zero. Other cofactor pairs are used without cancelling the zero row.
* For the right amplitude use **both** columns 3 and 4 in the generator list. The identity (G_i n_{m outer}+n_{i,2}a_{i,3}+n_{i,3}a_{i,4}=0) shows that changing to the other valid amplitude column rescales it modulo (operatorname{im}G_i). The induced graph-offset change lies along the own response, which is killed by the pinned normal read; it leaves (O^#) unchanged. If the chosen amplitude component is zero, the corresponding amplitude column is entirely an own graph term and its twelve cleared rows vanish. There is no division by (y_3). On the witness residue the old amplitude columns alone give rank zero in the degree-38 quotient at (y_3=0); using both gives rank four there.
* Every generator is homogeneous in the right coordinates. If the two chosen cofactor rows have right degrees (d_0,d_1), the four scale columns contribute a total of (8(d_0+d_1)+1) to each minor, before adding row weights. The first four row weights are (d_0,d_0,d_1,d_1), the next four are zero and the last four are one. In particular, the check covers (y_0=0) without affine homogenization of an already reduced numerator. The separate degree-38 quotient at (y_0=0) has rank four.

True lower profile or graph ranks are not classified. This is a necessary constraint for the stated regular branch, including its left projection closure after polynomial clearing. In particular, the argument does not discard zero-product limits by specializing an inverse scale. At the second witness, even the closed minor relaxation has no projective right root, not merely no nonzero-product scale.

## The symbolic equation

In (mathbb Q(i)[x][y]), let (A) be the two-by-two matrix of the (y_1^2,y_1y_2) coefficients of (F_0,F_1). Put (a=det A). Over (a
e0), normalize the two profiles by (A^{-1}) to obtain (P_0,P_1) with leading monomials (y_1^2,y_1y_2) in block degree-reverse-lex order ((y_1,y_2)mid(y_3,y_0)). Their restrictions to (y_0=y_3=0) are (y_1^2+p y_2^2) and (y_1y_2+q y_2^2). Put (b=a^2(p+q^2)) and (Delta=ab). The third monic reducer is
[
 P_2=(y_2P_0-y_1P_1+q y_2P_1)/(p+q^2).
]
It has leading monomial (y_2^3). The two binary profiles are coprime when (Delta
e0), so the full profiles are a homogeneous regular sequence. The monomial quotient by the three displayed leaders has the same Hilbert series as the two-quadratic complete intersection. Thus the three reducers form a standard basis throughout this left pivot open. The projective degree-38 profile quotient has dimension 152: its basis consists of (1,y_1,y_2,y_2^2) times all binary monomials in (y_3,y_0) of the complementary degree.

Each selected column of (C(x)) is the normal form of (y^eta g_j(x,y)) in this basis, with ((j,eta)) recorded explicitly in the receipt. Where the two profiles and all the minors have a common projective right root, its evaluation on the degree-38 quotient is nonzero: at least one degree-38 pure power evaluates nontrivially. Evaluation annihilates the 152 selected columns, hence (det C(x)=0).

A polynomial version is
[
 mathcal E(x)=Delta(x)det!ig(Delta(x)^{10660} C(x)ig).
]
Indeed the monic profile reducers have denominators dividing (Delta) up to constant factors, and ordinary degree-38 division eliminates at most (inom{41}{3}=10660) distinct monomials per column. The extra factor makes the polynomial necessary also at the uncovered left profile pivots, without excluding anything there. The determinant presentation, rather than the expanded polynomial, is the equation. It applies in (x_0=1); it can be homogenized with an extra factor of (x_0) to give a necessary equation that is vacuous at left infinity.

## Test on the known H component

The checker uses the **archived** second H witness, not a new fixed-left sample. At its left residue ((1,3,10,12)), with (i=5mod 13), the finite quotient has profile pivots (a=2,b=11), coefficient matrix shape (152	imes1752), and selected determinant (1). The calculated rank is on the homogeneous degree slice and therefore accounts for extension-field right roots and infinity. No reduction of the scale variables or localization by their product is used.

The exact characteristic-zero H witness is the algebraic Hensel point already constructed in dce315a1. The selected determinant is a unit at its left projection since the coefficients and the only profile denominators have good reduction there. Hence (mathcal E) is not identically zero on its H component. Its zero set on that two-dimensional component is proper and of dimension at most one. The equation alone does not bound its intersection with the other H components, solve the cut on this one, or supply a transverse or metric lift.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_left_projection.py) · [Finite-degree receipt](p05_doublet_carrier_rank4_left_projection-20261202.json).
