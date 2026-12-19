# A local charge derivative disagrees with the global character

Under [the same assumptions](ONE-SCALAR.md), the next necessary bound is

    rank_T C >= 606 · 65536 = 39,714,816.

No construction or exclusion at 606 is implied. At 595 first-order
strict closure and the generic character give incompatible traces of
the **same** charge word, not merely different choices of basis.

## Local derivative

The remaining 595 inventory in [the price enumeration](ten_next_band.log)
has the [vertex multiplicities](ten_595.log) of SPIN-JET517 in form
degrees 0 through 5 and types S,320, except that 165 occurs twice.
In particular there is no 55. Use the same angular test including
both heads. V is killed by every vertex charge. The only S is needed
one step earlier, and it must receive from both 165 and 330. Thus it
can map to V and possibly the other 165, not to 330. Its arrow to V
is nonzero; normalize it to beta(s,a), with (p,beta(s,a))=J(s,gamma(p)a).

Use the [six columns and conventions](SPIN-JET517.md), keeping the
unsymmetrized order A_s B_t + B_s A_t before adding the exchange.
The new route B_s A_t via 165 allows (2,no) and (4,yes), since the
inner word has degree three. The latter was already present. Aggregate
coincident columns; both have the same ordering of s and t.

The coefficient of (0,no) is 1/11. Indeed, fix a unit p as derivative
direction and take the vector input p. Project A_s B_t p to V.
Its symmetric part is J(s,gamma(p)t)p by the differentiated bracket,
since every A_s kills V. Its alternating part vanishes: Lambda² S is
1+165+330, none of which occur in V tensor Sym² V (metric contractions
and the two symmetric slots exclude the three-form). The map from
an intermediate spinor b to Hom(S,V) is s -> beta(s,b), with left
inverse given by identifying J(s,-) with its spinor and then contracting
the vector index by gamma and dividing by 11. This inverse vanishes
on 320. Applied to J(s,gamma(p)t)p it returns t/11. On the input
p the wedge route vanishes, leaving precisely the claimed coefficient.

With the seventh column appended, [integer elimination](ten_extra.log)
and this normalization force the ordered coefficients

    (120,-1056,-256,-129,-47,-8,-264) / 1320.

The [separate audit](ten_pf_audit.log) checks the full 192 selected
equations over the integers and a seven-pivot lower bound modulo 65521
including normalization. Contracting the **ordered** expression against
J inverse multiplies the two Clifford words in each column. Including
metric signs, their sums are respectively

    (1,10,-45,120,-120,210,-45) gamma(p).

For instance a matched spatial pair contributes a minus, and three
spatial letters contribute a minus reversed by moving p past three
letters in (3,no). Thus for f of SPIN12-GATE (factor 1/4), the
diagonal of its first derivative on S is

    1440/5280 gamma(p) = (3/11) gamma(p).

## Generic trace, independently of the arrows

Take the axis stabilizer Spin(10). On each type mu the trace on the
multiplicity space of f(tp) has linear coefficient T(mu) fixed by
the generic eigenvalues j-8 in exterior degree j, with the actual
multiplicity character X. Equivariant specialization of C gives the
same derivative trace in the regular frame. Off-diagonal blocks
between distinct Spin(11) types never enter this trace.

Here is the inversion. Only half-integral types are needed. On each
Spin(11) irrep L of half-integral highest weight there is just one
vector operator up to scale: the vector tensor rule gives L once
(the zero vector weight contributes once, no shifted term folds
back). It can be taken to be the epsilon contraction of five rotation
generators with the remaining vector index free. At p this becomes
the Pfaffian of the ten transverse rotations. On a Spin(10) constituent
of doubled highest weight mu it acts by a fixed nonzero multiple of

    P(mu) = product_i (mu_i + rho_i),     rho=(8,6,4,2,0).

For clarity, the transverse element is central by alternating
invariance. Its highest-vector eigenvalue is a polynomial of degree
at most five by ordering rotation words with raises last. Its degree
five part is the restriction to the Cartan of the commutative
Pfaffian, a nonzero multiple of the coordinate product. It is invariant
under shifted Weyl reflections: at a nonnegative integral simple-root
label m, lowering the Verma highest vector m+1 times gives another
highest vector of reflected shifted weight, with the same central
eigenvalue. Polynomial identity extends this across all labels.
One coordinate reversal changes the Pfaffian sign and can be taken
to exchange the two end nodes while preserving positive roots.
In shifted coordinates the polynomial is therefore odd in each
coordinate, proving the formula. In particular it is nonzero on
half-integral types.

Normalize P by its value at mu=(1,1,1,1,1). Thus dividing T by this
normalized polynomial gives the ordinary multiplicity-free branching
sum of the diagonal coefficients, including traces over repeated
parent types. At mu_j=(3 repeated j,1 repeated 5-j) the inverse
normalization factor is (11-2j)/11. Taking the alternating sum recovers
the single S coefficient: interlacing leaves the parent 11111 once,
and every other contributing parent has first coordinate >=3 and
tail of b threes and 4-b ones, so occurs exactly at j=b,b+1.
On S the normalized operator is gamma(p) up to sign.

[Direct fold](ten_pf.log) yields the six T values
(-4,12,16,9,12,16). [Opposite polarization](ten_pf_reverse.log)
gives their negatives by summing all 1920 D5 Weyl terms directly;
it builds X as Sym²(10)+2 Lambda²(10)+10 tensor Lambda²(10).
Thus the absolute coefficient is 65/11, impossible against 3/11.
No sign choice changes this conflict.

## Coverage to 605

Use [the sieve](ten_sieve.log). The other 595 and 596 fail the
isolated-axis test, 603 the pair count. At 605:

* Axis 00 | 344 | 7: the only principal triple that can contribute
  at order two is 344. Its determinant thus has order at least four
  by the third elementary coefficient and parity. The other blocks
  cost at least two each. Any crossing uses two jumps of at least
  three and there are only two possible zero-cost edges in all.
  This contradicts order six.
* One scalar and a single S: its only possible outgoing type S
  is already needed below it, so it is killed by all charges and
  has depth at least nine. The proof of ONE-SCALAR from that point
  applies even with a second 330. Both head multiplicities are at
  most two.
* Axis 0245: the isolated-axis test applies.
