# Distinct 660..769 inventory window and clarification of the jet proof

Keep precisely the [parent-independent hypotheses](PARENT.md). The lower
bound on the total generic field rank is now **673 × 65536 = 44,105,728**.
At this point there are 13 undecided inventories in this window, not 13
realizations. Smaller branch results and the 4D control do not assert
the full target.

## Independent arguments in the last proof

For clarity on [the extra 36](BRIDGE.md), Ann(R) in W10 is exactly
the joint kernel of Y, so Y kills P. For independent x,y, not just equal
labels, the zero-momentum bracket gives

    Y(y) X(x) w = -X(x) Y(y) w in L.

The two sides of this identity need no division or choice of first
derivative. Every element of R' vanishes on L. Thus every transposed
image Y(y)^t R' annihilates all X(x) W10, and all X(x) L' are in
the kernel of every Y(y). With i=1,2, let a_i,b_i be the multiplicities
in these two enlarged images and m_i the independent mixed ranks.
The inequalities for the 650 and 651 cases are separately

    a_1 + b_1 + m_1 ≤ 5,     a_2 + b_2 + m_2 ≤ 4.

Only then add, using a_1+a_2≥3, b_1+b_2≥3 and m_1,m_2≥2. There is
no claim that the extra copy has to be the same type on opposite sides.
A separate hand review agreed with this orthogonality, the trace check
and the last dimension step, not an independent enumeration of the
character tables.

## New data

[Screen](../window770.rs) uses the same Euler inequalities, only at costs
660 through 769. [Audit](../window_audit.rs) checks the package costs in
Dynkin labels including the 660, checks the first-coordinate cutoff at
10 and 11 (then use monotonicity in Dynkin labels), and counts the box by
a partition recurrence. The 8,642,374 inventories yield 201 positives,
including none using the 660. This is a box-size and handoff check,
not a second computation of all the character coefficients. See
[the list](../window_audit.log) for the counts and all remaining vectors.

The following extensions of the prior tests are used:

* At height 14 nothing changes. At height 12 the vector test needs
  only that the entire top have dimension less than 16; the code checks
  this. A surviving scalar with a=c=1 still has at most two 84s on the
  second step in the absence of the four-form and paired middle forms.
* For two spinor copies the same three large relations suffice. Replace
  513 in the cycle inequality by 512+n_1+8n_3. The right side is still
  smaller than both 432 and 560-231.
* For one spinor, neither 024 nor 0124 can be a first image. Use the
  conjugation equation of BRIDGE with output grade 0. Only the skew
  grade 2 contributes, and its conjugation sum cannot give the
  traceless rank-one correction. Similarly 123 fails for output grade
  2. [Exact Gram determinants](rows01.log) compare the coefficient
  columns and the same columns with the required right-hand side.
  Only the tests on a grade **present** use that right-hand side.
  For an absent projection the equation is homogeneous.
* For n_3=n_5=2 there is still a single available vector grade 1.
  Therefore the two supports are still 023 and 124, even with extra
  singlets. The same spare 36, T1 and T2 budgets and mixed minors apply:
  adding the 10 changes only T0 at height 9. For n_3=3, n_5=2,
  n_1=0 there is no singlet and the 2,3 side would need 123.

The first remaining case is 673. Its height-10 vector budget is now
two; at height 9 the T1 budget is six, not five. The 10-versus-9 proof
cannot simply be recycled.
