# Independent degree-four quotient audit

PASS for reduction.tsv d8075308… and basis.json 3ad676f7….
This is the degree-four coefficient quotient of the **ordinary eleven
vector quadrics**, not the 66-generator Cartan quotient. No elimination
or physical evaluation was repeated.

Write r for the number of labels 16–31, so bidegree is (4−r,r).
The corresponding doubled boost weight is 2r−4 in degree four.
The bound ordinary lambda resolution has, through internal degree
four, generators 1 in degree zero, V in degree two, and V⊕Λ²V in
degree four; the next slot starts at degree five. This is the
ordinary comparator's pinned Betti completeness premise. In the
boost splitting V has weights −2,0,2 with dimensions 1,9,1.
Consequently the degree-four syzygies have r=1,2,3 multiplicities
10,46,10 (Λ²V contributes 9,37,9). The degree-two multiplier
counts are 136,256,136. Convolving these with 1,9,1 and subtracting
the syzygy counts gives the expected pivot counts below.

| r | 0 | 1 | 2 | 3 | 4 | total |
|---|---:|---:|---:|---:|---:|---:|
| Raw monomials | 3876 | 13056 | 18496 | 13056 | 3876 | 52360 |
| Ideal dimension | 136 | 1470 | 2530 | 1470 | 136 | 5742 |
| Standard monomials | 3740 | 11586 | 15966 | 11586 | 3740 | 46618 |

The direct Rust reader checked every packed label, strict pivot order,
lead coefficient +1, uniqueness of terms, bidegree conservation and
absence of any tail pivot. All 71,346 signed terms were covered;
the maximum coefficient magnitude is 2. Independently read the
ordered coefficients from the pinned SQPGATE1 matrix and combined
the two orders of each unequal label pair. For each of the eleven
quadrics, the three monomial multiples by x₀², x₇x₂₁ and x₃₁²
had exact zero table normal form. Reversing a sign in each of these
33 controls gave a nonzero result. These are signed spot checks,
not a second proof of ideal membership of all rows; the producer's
construction and complete generator-reduction assertion supply
that part.

Replay: compile audit.rs with release rustc and pass reduction.tsv
and the SQPGATE1 file of SHA-256
330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b.
