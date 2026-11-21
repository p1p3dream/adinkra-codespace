# Indexed gamma lowering and leading bosonic source recursion

Do not assume an indexed two-lower gamma equals the paper's unindexed
spinor-product shorthand. Appendix A explicitly distinguishes right-index
raising/lowering from ordinary matrix multiplication with the charge matrix.
Use the saved source archive and its main.tex and ancillary superfields.txt.

For the lower-upper two-form word M_alpha^delta, direct tensor lowering is
T_alpha,beta=sum_delta M_alpha^delta C_beta,delta. Ordinary shorthand uses
sum_delta M_alpha^delta C_delta,beta. They differ by a minus sign. Construct
both from the actual source matrices, transport by B=T/4, restore i^2, and
check all 55*1024 entries, including a wrong-index control.

Then replay the leading bosonic C recurrences over a free exterior algebra
in v^a=(lambda gamma^a theta) and w^ab=(lambda gamma^ab theta), both odd.
No Fierz or pure-spinor identities are required for this leading reduction.
Use h_ab0=-epsilon_ab and h_beta^a1=(theta gamma^b)_beta epsilon_b^a/2.
With sigma=-1 for indexed versus shorthand two-forms, the contracted first
C coefficient has metric part

  2 C_lambda,ab1 = sigma (w_a^c epsilon_bc-w_b^c epsilon_ac)
                   -v^c c_cab.

Apply the displayed C_a,beta,delta and C_beta,delta,epsilon recurrences,
retaining the order of every odd factor. Independently reduce the ancillary
C_a,lambda,lambda theta^2 expression, and compare both with the displayed
leading result 8 U=-3 T(epsilon)-sum v^a v^b v^c c_abc.
Evaluate every formal coefficient: 199650 metric and 27225 three-form slots.
Repeat with sigma=+1 as an actual wrong-index input and detect the resulting
metric discrepancy. Also mutate a saved polynomial coefficient.

This test distinguishes a real source coefficient discrepancy from a
right-index conversion mistake. It does not determine physical field phases,
SUSY parameter ordering, momentum terms, or an off-shell interpretation.
Scientific matrix and exterior-polynomial arithmetic is entirely GPU work.
