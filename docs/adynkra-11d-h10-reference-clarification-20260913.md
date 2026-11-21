# Clarification of the h10 reference-vector terminology

The recorded h10 is the image of T10=2z^2-4v5 v(-5). It is a weight-zero
reference vector with components in both 54 and 1 under Spin(10), not a
pure stabilizer scalar. References to the "scalar component rank" in the
smaller-lift writeup mean the rank of this scalar-containing reference
matrix. The measured ranks and the explicit T10 formula are unchanged.

In the two-constraint proof, the statement that each reference vector
generates its respective 54,10,1 summand should be read as follows:
T0 generates54, T5 generates10, and T10 supplies the remaining scalar
summand modulo the already tested54. The constraints are Spin(10)
equivariant, so vanishing on54 and on T10 proves vanishing on1 as well.

This corrects that wording, not the global identities or the matching
rank bounds. The raw h10 odd-sector vanishing was checked directly, so
no assumption that h10 itself is invariant enters the common-kernel
argument. Existing sealed proof files are retained without modification;
this clarification is an explicit supplementary record.
