# Published pure-spinor source Clifford convention gate

Source: Ben-Shahar and Guillen, arXiv:2305.19898, Appendix A.
https://arxiv.org/pdf/2305.19898

Construct the printed tensor-product sigma matrices, the 9/10 axis exchange
and spinor block permutation on the GPU. In the block formula, distinguish
the lower and upper ten-dimensional gamma matrices: they have opposite
time entries. This distinction is suppressed in the displayed block
notation. Keep the literal same-time-sign interpretation as a failing
control, rather than silently accepting gamma matrices with a wrong metric.
Require the stated 11D Clifford identity and charge-conjugation symmetry.

Strip the common imaginary factor from the symmetric one-gamma matrices,
calling the result S_a. With the printed upper charge matrix J, use the
real column-spinor Clifford generators Gamma_source=J S_a. Solve an exact
intertwiner to the stored physical Clifford generators. The first ten
generators determine a candidate; check the eleventh explicitly and record
any necessary spatial-axis reflection, never silently swapping orientation.

Construct candidate intertwiners by averaging matrix units over the ten
Clifford involutions. All averaging, selection, rank/invertibility and
coefficient checks must occur on the GPU. Verify all generator equations,
T^T T=cI with c nonzero, and T^T J T=kC with k nonzero. Export T, c, k,
the source gamma matrices and the exact coordinate reflection. These checks
prove an invertible Clifford and charge-conjugation convention map.

This is a prerequisite for comparing the normalized source representatives,
not that comparison itself. The one-gamma and two-gamma bilinears have
different phase/sign conventions, which must be carried into the field and
supersymmetry comparison. No full source chain map or irreducibility claim
follows solely from this finite Clifford join.
