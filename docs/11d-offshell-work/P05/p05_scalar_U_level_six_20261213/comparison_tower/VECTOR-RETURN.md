# A vector return bound and a trace test at arbitrary rank

Use the characteristic-zero strict local [free deletion](FREE-DELETION.md)
hypotheses. Here all multiplicities are **whole Spin(11)** multiplicities
at the vertex, not transverse or raw height multiplicities. Write V=11,
S=32 and T=320, the gamma-traceless part of V tensor S. Suppose

    m(1)=m(S)=m(165)=m(330)=p,   m(55)=0.

Let v=m(V), n=m(T), and r the multiplicity rank of the vertex charge
from V into T. Then

    v <= 4,     n >= v + 2r.

If n < v+2, necessarily all vertex charges kill V and the absolute
Pfaffian trace numerator on S must be |11p-8v|. There is no hypothesis
on m(462), head selection or grading, and no numerical price cutoff.

## Conventions and normalization

In a regular equivariant frame put A_s=Q_s(0), B_s its derivative
along a unit momentum h. Use skew J with gamma_i skew-adjoint,
gamma(h)^2=1, and

    {Q_s,Q_t} = 2 J(s,gamma(momentum)t),
    f = (1/4) sum_ab (J inverse)_ab Q_a Q_b,
    [f,Q_s] = Q_(gamma(momentum)s).

See [SPIN12-GATE](SPIN12-GATE.md). Write N_R for f(0) on the
multiplicity of R. These nilpotents commute across every vertex arrow.
Indices may be computed in orthonormal coordinates, or with metric
signs on matched blades. Write g_I for an ordered Clifford blade.
J(s,g_I t) is symmetric for degrees 1,2,5 and skew for 0,3,4.

By generation the arrow from S to scalars is onto on multiplicities.
Normalize it to J(s,u) times the identity on P of dimension p. By
[PAIR-GATE](PAIR-GATE.md) the two-letter projections to scalars
from both form types j=3,4 have full rank p. Thus each arrow on
a form I of that degree into S can be normalized to g_I s times
the identity on P. All four constant blocks are now the same N.
The arrows V and 462 into S are zero: composing with the scalar
row would give symmetric two-letter projections. The return from
scalars into S is s times -N/8 since contracting J with J inverse
in the indicated order gives -32.

Write W_j for S to j-form on multiplicities, with components
J(s,g_I u) for spinor u. Write w=W_1. Both w and the arrow d
from T to V are onto by [VECTOR615](VECTOR615.md). In these
conventions the S to S loop rows of [RETURN661](RETURN661.md)
apply unchanged: neither V nor 462 returns to S, and 55 is absent.
The columns through 3,4,0 have the only relation (1,-1,15)
([exact rows](ten_transfer.log)). Therefore

    W_3=-N/120,     W_4=N/120.

## The other outgoing vector path

Represent T by tuples b_i with sum gamma_i b_i=0, writing gamma_i
for Clifford generators. The V component of A_s on T is J(s,b_i)d.
For j=1,3,4,5 write U_j for the arrow on form I to T in the frame

    (1_{i in I} - j/11) gamma_i g_I s.

This is the gamma-traceless projection of contraction of the form
with axis i followed by Clifford action. It is nonzero and unique
by multiplicity one in S tensor T (equivalently the minuscule rule
in S tensor each form). In particular a=U_1 has rank r.

Take the symmetric two-letter equation from form I to V. Only S
and T can intervene. For j=3 take i in I: gamma_i g_I is of
degree two, symmetric after J. For j=4 take i outside, giving
degree five, again symmetric. The two equations read

    w + (8/11)d U_3=0,    w - (4/11)d U_4=0.

Next take the symmetric equation from S to T. On the four
multiplicity products (a w, U_3 W_3, U_4 W_4, U_5 W_5) it includes

         0  -64    32    48
         0  -56  -104   152
         2  -36    84     0.

Here multiply by 11 and allow an overall row sign. In the
[five-bit calculation](ten_reg320.rs) the summand for blade I is
its metric sign times (11 times axis-10 membership minus j)
times the indicated spin component of g_10 g_I s times
J(t,g_I u), plus exchange. Axis 10 acts by parity, an overall
output sign. See [rows](ten_reg320.log). An independent
[exterior reader](ten_regular_edge.rs) constructs the contraction
before projecting, checks the trace and both symmetric coefficients,
and gives the [three individual inputs and outputs](ten_regular_edge.log).

Apply d to these equations. Since d U_4 W_4=2 d U_3 W_3, the
first row kills d U_5 W_5, the second kills d U_3 W_3 and the
third gives d a w=0. Thus d a=0. All two-letter returns V to V
vanish, in particular N_V=0. Now w N=0. The rows of w give v
independent scalar functionals killed by the transpose of N.
In their depth filtration the only possible leading primitive
slots on the head are 1408 at 3,13 and 4224 at 5,11, each at
most once by PAIR-GATE. This proves v<=4.

Without d the same three rows give

    (U_3 W_3,U_4 W_4,U_5 W_5) = -(7,5,6) a w / 84.
    N_T U_3=10 a w,      N_T U_4=-50 a w / 7.

Thus rank N_T >= r. Its kernel contains im a (dimension r, killed
by d), and contains im(5U_3+7U_4) which maps onto all v vector
multiplicities under d, since d(5U_3+7U_4)=99w/8. Taking a section
of this surjection gives nullity >= v+r, proving the bound.

## Comparing the same derivative on both fibres

If r=0 then A kills V. Put L=partial_h f at zero. Write its
S diagonal as gamma(h) times K, and its V to scalar block as
(h,-) times l. On vector input h tensor y the vector output
of A_s B_t is exactly J(s,gamma(h)t) h tensor y. The symmetric
part follows from the differentiated square; the skew part
vanishes since 1,165,330 in Alt^2 S are absent in V tensor
Sym^2 V. Write B_t on this input into S as t tensor c y.
Taking the gamma trace discards all T contributions and gives
11 w c=I_v. Indeed the trace of the output contracts gamma(h)
with gamma(h) on t. In L only A_s B_t contributes on this input;
the scalar projection is contracted J(s,t) times c, so l=-8c.
This is [LOOPS651](LOOPS651.md) with multiplicities retained.

Differentiate the commutator from S to scalar, writing the charge
derivative there as J(s,gamma(h)u) times R. This yields

    [N,R] + l w - K = -I_p,   tr K = p - 8v/11.

On the non-null ray the very same f divided by ray parameter
acts in each Clifford simple with eigenvalues j-8: the creating
half raises by one by the commutator, and centering follows
from zero trace of a sum of commutators. Equivariant specialization
identifies these multiplicity traces with traces of L. Hence the
six-term [Pfaffian inversion](PFAFFIAN606.md) must have absolute
numerator |11 tr K|. This uses neither simultaneous diagonalization
at zero nor any identification of the vertex action with wedge.
