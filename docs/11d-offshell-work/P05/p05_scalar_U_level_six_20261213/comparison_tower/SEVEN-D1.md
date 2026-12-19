# A missing vector caps the whole first annihilator

Continue [SEVEN-5311](SEVEN-5311.md) in the same strict, local
free deletion problem. This removes **104,77,45,44,15,14,9**.
There are 21 pending seven-package supports, not 21 examples.

## The height-15 bound

Consider the three remaining lists starting 104,77,45,44.
The top at 16 is d=x104 transverse scalars. By the pullback
argument of [SEVEN-LEVI](SEVEN-LEVI.md), d<=1: only length 13
can occur and Alt^13 S is dual to Alt^3 S=3111+3311, so only
one 3111 and no 3333. Thus d=1. Put c=x77, s=c-d.
The first layer is (d+c)S. The two first images L and R both
have d spinors and annihilate one another, so s>=0.

At 14 include the vector descended from 16. Subtract the mixed
swap (one d per grade) and the original two-letter images (2d
in each of grades 2 and 3). With b=x45-x44 this gives

    (u0,u1,u2,u3,u4) = (s-b,c+b,s-b,s+x45-d,s).

In particular u0=u2, u1+u2=2s and u4=s. The spinor spare
argument in [SEVEN-SHORT](SEVEN-SHORT.md) forces u1=0. This
is a literal missing G1 on **all** of Ann(L) on the indexed
dual side. Indeed the mixed swap exhausts that multiplicity,
and no G1 is in either pure two-letter image. Consequently
c+x45=x44.

Now take the height-15 covectors in Ann(L), of multiplicity c.
They are killed by every transposed forward lowering toward
the top. In the pullback of each covector to words on the
head, every negative slot vanishes: anticommute its operator
to act first on the covector. Every off-Levi positive root kills
the covector too since 15+2=17>16. In each length separately
the letter part already consists entirely of positive slots,
on which the positive off-Levi roots act by zero. The head
coefficient must therefore be in their common kernel. It has
height 3, by the highest-weight argument of SEVEN-LEVI. In
particular **no length-14 term with height-one head survives**.
Only length 12 is possible. The pullback is linear and jointly
injective since words on any equivariant lift of the head span
the module. This gives an injection on multiplicities into the
two highest spaces of Alt^12 S tensor S at 3111 and 3333, with
the occupied-slot projection to G1 zero (D1).

## Two readers and the finite certificate

In [the projector calculation](ten_spare_d1.rs) see the rows
labelled [6] in [its log](ten_spare_d1.log). The ranks modulo
65521 are 161/162 and 10/11. The [blade reader](ten_d1_blade.rs)
contracts a letter a with the marked spinor f using
(a,gamma_i f), for all nine axes, instead of the sandwich
projector. With opposite pivot order over 1009 its [nullity
bounds](ten_d1_blade.log) are again 1+1. Hence c<=2. Neither
modular deficit is needed as a lower bound on nullity.

The [checker](ten_d1_cert.rs) verifies the column formulas on
the three lists. For the one ending 15,14,9 every rank ray has
c+x45-x44 nonnegative, so only equality rays are used. Each
has d+c>0. Bounding each of x45,x15,x14,x9 by its maximum
ray ratio to d+c times 1+c and rounding down gives boxes
(2,1,3,2) and (3,2,5,3). For positive integers these have
12+90 points. The six signed prices in [the ledger](ten_d1_cert.log)
are nonnegative on **every equality ray**, yet leave successively
31,17,5,2,1,0 points. Their order is the seven original package
indices. [Price discovery](ten_d1_point.rs) uses only verified
separations, not a convergence claim. The distinct polar
enumeration in ten_d1_grid also found no point on this list.
The preliminary ten_d1_bound column guess and the short
ten_d1_price search were unsuccessful and are not inputs.
No exclusion is asserted for the other two lists.
