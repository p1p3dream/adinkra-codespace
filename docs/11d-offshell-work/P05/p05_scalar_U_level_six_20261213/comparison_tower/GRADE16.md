# The isolated 3520 fails one grade lower

With the conventions of [SLICE3520](SLICE3520.md), consider the unique
3520 second-order output of [ORDER2](ORDER2.md), without other types.
Its image cannot be free over the completed eleven-momentum ring in
characteristic zero. A single weight requires at least **186 generators
in rank 184**. This does not contradict the grade-17 summand calculation.

## Restrict the putative free quotient, not the embedded image

Suppose C = im F is free, for F on the free cubic cover. Restrict the
surjection to C and the injection from C to the target separately
to the transverse three-space T3. Write C' for the pullback of C.
Surjectivity survives. The latter map stays injective: its generic
rank on T3 equals rank C, because F has full generic rank at any
non-null momentum (rotation and theta scaling), and C' is free over
the domain. Thus C' identifies with the actual image over T3 **under
this assumption**. One cannot base change an image this way in general.
Since the first four torus coordinates fix T3 pointwise, every weight
of this restricted image is a summand and hence free over T3.

Use doubled weight w=(14,8,6,4), total first-four grade 16. The
coefficient top is grade 5; theta has maximum 12. Hence the output
uses only coefficient grades 5 and 4 with theta deficits 1 and 0.
The raw cubic input has grade at most 6 and uses theta deficits
0 through 2. Keeping all cubic monomials is valid by surjectivity of
the cover and because the functional kills the polynomial relations.

## The finite test

Write F0 for the matrix at zero, Fi its three first derivatives.
In the quotient by the square of the maximal ideal the actual image
has vector-space dimension equal to the rank of

    J = [ F0  0   0   0  ]
        [ F1  F0  0   0  ]
        [ F2  0   F0  0  ]
        [ F3  0   0   F0 ].

Here "actual image" means the image in the truncated target, not the
abstract base change of the image module. Its multiples by the maximal
ideal span exactly 3 rank(F0) dimensions. Thus the minimal number of
generators of the image module is **at least** rank J minus 3 rank(F0).
This uses just a surjection onto the truncated image. At w we obtain

    rank F0 = 182,    rank F(non-null) = 184,    rank J = 732.
    732 - 3(182) = 186 > 184.

The non-null value gives the rank over T3: rotations in the remaining
three directions and scaling preserve w. A free module over this local
ring of rank 184 needs only 184 generators, a contradiction. As a
negative control, w=(11,11,9,1) has ranks 48,50,194. Its rank jump
alone proves nothing; this test gives only 50 generators there.

## Two constructions

Both start at the integer highest functional [bank](function3520.tsv)
verified in SLICE3520, with one distinguished spinor and a symmetric
quartic. Insert a letter j by polynomial multiplication, then use
operator c_i c_j with i the distinguished letter, j acting first.
The theta conventions are those of [LAST1144](LAST1144.md): minus
momentum wedge, skew complement form, parity and the two fifth-mode
Clifford letters. Include both wedge factors in the non-null test.

* [Column construction](grade16.rs) uses signed exchanges and the
  fifth flip for the eight top rows, then dual action by the roots
  e_i and e_i +/- e_5 (first four i). This spans the next layer by
  the highest-weight construction: only one degree-one lowering
  may occur; the Levi action preserves that root span. In the split
  cubic description a reverse replacement counts occurrences of
  the new low letter in the input monomial, separately from the
  two distinguished slots. Integer column elimination uses gcd
  reductions, 248 output rows with redundancies, and two non-null
  directions [log](grade16.log).
* [Independent row construction](audit16.rs) closes the original
  functional under the five simple dual lowerings, with at most
  one occurrence of the fourth simple root. It eliminates dependencies
  before inserting either derivative, giving 8 and 56 independent
  functionals. It enumerates all cubic inputs, reverses theta order,
  computes skew signs from inversions, and reduces rows at the last
  pivot. At w this gives 1464 columns and 224 independent target
  coordinates, with the same three rational ranks. Omitting the
  double wedge changes 184 to 218 [log](audit16.log).

Use Rust edition 2021, optimized with overflow checks. From this
directory pass grade16 the arguments 'function3520.tsv 139 140' for
the control or 'function3520.tsv 247 248' for the witness; audit16
takes no arguments. No assertion is made for mixtures with other
output types or for unrestricted gauge complexes.
