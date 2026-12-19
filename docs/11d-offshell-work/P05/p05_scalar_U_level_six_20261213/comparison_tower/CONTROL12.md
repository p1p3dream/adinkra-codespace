# Why the first 1144 test did not detect the jump

In the transverse three-space of [TOP17160](TOP17160.md), the
maximum common total grade for 1408 -> 1144 is 16. Both coefficient
tops have grade four: U tensor W and the traceless symmetric pair
of U. Only the twelve zero letters matter. The top multiplication
is nonzero by the x y_01 b test of [LAST1144](LAST1144.md); there is
a unique projection. Write it as the symmetric trace-free part of

    (A f)_ij = sum_a c(i,a) f_(j,a).

On one non-null binary form the Clifford action is a direct sum of
64 copies of the simple exterior algebra of six modes. Null labels
give annihilation and creation after rescaling. [Row elimination](edge12.rs)
at 65521 on that simple gives rank 578 out of 768 columns, hence
a characteristic-zero kernel cap of 190 times 64 = 12160.
The rank is a lower bound by reduction of the integral matrix.

In fact these 12160 kernel directions lift simultaneously on this
slice. The polynomial map

    (B g)_(i,a) = sum_b c(i,b) g_ab

from symmetric binary tensors lands in ker A by the Clifford
anticommutator (only trace remains). At zero these give 11904
independent columns in the modular control. To see the extra lifts,
let w=(1,s), beta_i=theta_(i,0), alpha_i=theta_(i,1)-s beta_i.
If the binary momentum matrix is P, write P(w,-) in each pair as
q beta_i + r alpha_i with q=P(w,w). Set

    L = product_i (1+r beta_i alpha_i) times the ordered alpha_I

for any subset I of the six sites. Contraction by w kills all alpha
and differentiates beta to one, so c(i,w)L = -q beta_i L. Applying B
to w squared times L and cancelling the common polynomial q in a
free target proves that f_(i,a)=w_a beta_i L is a kernel vector.
This prescribes polynomial vectors with no denominators. The
[columns at zero](edge12_lift.rs) for s=0,...,7 reach [12160](edge12_lift.log)
including B. An invertible minor at zero makes these lifts a summand;
the generic cap shows it is the entire kernel over the domain. Thus
the top test over the three-space passes. It was **not** enough to
decide the full image. LAST1144 uses a different grading and a momentum
derivative outside that test.
