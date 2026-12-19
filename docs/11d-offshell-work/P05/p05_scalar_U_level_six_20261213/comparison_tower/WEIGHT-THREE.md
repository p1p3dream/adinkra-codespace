# Next homogeneous symbols: the two independent counts

Keep [the weight-two assumptions](WEIGHT-TWO.md). Count individual
coefficient functionals before imposing a choice of output space.
The homogeneous weight-three PBW terms have shapes c wedge c wedge c
and p c. The latter cannot be ignored.

For a strict map on N to a T-free theta target the induced map at
the vertex kills the entire marked first-symbol image by naturality
of Tor_1 (the target has zero Tor_1). At theta degree three this
includes all 231 classes: metric and three-form. The cubic leading
functional therefore factors through d_3 on this degree: it vanishes
on incoming boundaries and on the remaining cohomology, hence on
all cycles. Conversely any such functional extends, by choosing
a projection on the quartic coefficient times two exterior letters
and using the actual two opposite derivatives after D_3. At the
vertex this realizes the functional with antisymmetrization fixed by
evaluation. These lifts are strict and kill D_2. Equivariant lifts
use complete reducibility.

After subtracting such a lift there remains only p c. By the
[one-letter argument](FIRST-ORDER.md) this is P(p) D_3 with P linear
in momentum. The kernel of leading-symbol extraction is precisely
this space, with no relations by generation. Thus as Spin(11)
characters, with S the spinor, V the vector, and Gamma the quadratic
pure-spinor ring,

    leading = Gamma3 exterior^3 S - Gamma2 exterior^4 S
            + S exterior^5 S - exterior^6 S - (Sym² V + exterior^3 V)
            = Gamma4 exterior^2 S - Gamma5 S + Gamma6,
    total   = leading + V Gamma4.

The two computations are the two halves of the total-degree-six
Koszul strand: only the indicated 231 classes survive, by the
[graded resolution](CROSS-CUT.md). In the second computation form
Gamma6 independently from the polynomial resolution as

    Sym^6 S - V Sym^4 S + (V + exterior^2 V) Sym² S
        - S S - (Sym² V + exterior^3 V).

[Rust character check](weight3.rs) uses exterior and symmetric
weight recursion and signed Weyl folding with dimension checks.
The two leading characters agree type by type, not just by size.
[Results](weight3.log): 14,881,009 leading and 512,798 lower
coordinates; 15,393,807 total. The 39 types have multiplicities

    multiplicity     1   2   3   4   5   6   7   9
    number           8  13   8   4   3   1   1   1.

Pure lower outputs are already excluded by [MOVING](MOVING.md).
This inventory is not a rank test on mixed outputs and does not
license treating a lower-order exclusion as monotone.

[Two Cartan outputs](W3-CARTAN.md): the isolated 66644 and 66642
and their joint list fail at the origin. Other lists need their
own kernel and character bounds.
