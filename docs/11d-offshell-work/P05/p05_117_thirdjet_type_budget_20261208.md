# A three-channel upper bound for the cubic Maxwell test

This is preparation, not a third-order pass. It applies to the branch w0=0 with w1=g(i_p v) and any second correction chosen as an equivariant linear function of p tensor i_p v on the relevant subspace. Such a choice is available whenever the second-order primitive gate passes on that subspace: split the surjective map onto closed images equivariantly in characteristic zero, then extend linearly to the full tensor product by a complement. This note does not bind the grading of the 1386-component comparison.

Write a=i_p v, so i_p a=0. The cubic source pi Phi_2(p)a+t(p)w2 is linear on tensors p^2 tensor a in Sym^2(V) tensor Lambda^3(V) (identify vector/covector via the metric). The diagonal span of these tensors lies in the kernel of the trace contraction c=sum partial_i tensor i_i, since c(p^2 tensor a)=2 p tensor i_p a=0. This suffices as an upper bound; no span equality is needed.

The row with maps lowering both symmetric and exterior degree is exact at bidegrees (1,2) and (0,1): c^2=0 and h=sum x_i tensor (e_i wedge -) satisfies ch+hc=(11+d-k) id on (d,k). Hence the kernel at (2,3) has character
    Sym^2 V tensor Lambda^3 V - V tensor Lambda^2 V + V.
Its dimension is 66*165 - 11*55 + 11 = 10296. The included integer Weyl character calculation decomposes this as one copy each of
    (1,1,1,0,0): 165; (2,1,1,1,0): 3003; (3,1,1,0,0): 7128
in orthogonal highest-weight coordinates. Thus there are at most three cubic source types before any differential computation. If the homogeneous comparison continues with the same engineering grading, the cubic target has exterior degree ten; no cohomology or obstruction at that degree is claimed here.
