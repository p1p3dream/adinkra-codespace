# Frozen4290 null-fiber contraction check

Use p=(1,1,0,...) contravariant, v=(1,1,0,...) covariant, metric(-,+,...).
For every elementary five-form B construct

    H_b = 42 v_b B - 7 i_b(v wedge B) - 6 e_b wedge i_v B.

Here i_b contracts the coordinate vector and e_b is its metric-dual covector.
This is42 times the traceless-hook projector on v tensor B. Check wedgeH=0
and metric-traceH=0 for all462 columns, directly from exported-hook coordinates.

The contracted462x462 matrix M has blocks70 on forms containing neither0 nor1,
72 on forms containing both, and [[71,13],[13,71]] on the paired one-index
sectors. Define integer N with blocks1044,1015 and [[1065,-195],[-195,1065]],
respectively. Check all entries of MN=73080 I by independent int64 dot sums.
This certifies rank462 at the chosen null momentum. Export M and N. Check
all changed-output controls. No sampled rank is used.

This is a fiber-specific witness, not a polynomial right inverse uniform in
momentum and not a source-normalization or supersymmetry join. All broader
pointwise claims use the separate analytic proof in the source contract.
