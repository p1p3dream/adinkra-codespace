# Exact quartic finite-subgroup reconstruction

## Scope

This certificate constructs all quartic coefficient polynomials with each
of the2048 tensor-index characters of the pinned finite spin subgroup.
It supplies the charge-coordinate reduction needed for W-to-G A4.
It does NOT construct A4 coefficients, enforce every Lorentz-generator
condition on an arbitrary polynomial, complete higher closure, or prove
an off-shell or unrestricted irreducibility theorem.

The incoming82-suite chain includes the full Clifford multiplication
check and suite81's exact unsigned quartic orbit inventory. The actual
FERMRES1 rotations and CHGORBT1 data are read and hash-bound.

## Transformation law

For a W-to-G quartic coefficient let K be the XOR of the target G mask
and the two source Weyl masks. Under an even Clifford word A, normalized
spin action on a charge variable is c_A S_A, with c_A^2=eta_A.
The tensor character is chi_A(K)=(-1)^popcount(A intersect K).
Because c_A^4=1, the coefficient polynomial obeys

    T(S_A xi)=chi_A(K) T(xi).

For a monomial xi_a xi_b xi_c xi_d its transport sign is therefore
chi_A(K) s_A(a)s_A(b)s_A(c)s_A(d). The xi variables commute. Sorted
ordinary monomials, including repeated indices, incur no factorial
factors when the signed permutation acts.

## Stabilizers, not just representatives

The inventory contains52360 quartic monomials and1768 orbits under
common XOR translation of their four indices. Some orbits have size8
or16 rather than32. Their stabilizers can force a coefficient to zero.

For EACH K and canonical orbit, the GPU checks every one of the1024
even words until it finds a word that fixes the monomial with sign-1,
or exhausts them. A negative stabilizer forces that coefficient and its
whole orbit to vanish. Otherwise one free coefficient is permitted.

A negative word is retained for every forbidden pair, and a separate
kernel verifies it is even, fixes the actual monomial, and has sign-1.
For allowed pairs, the GPU builds transport using one representative
of each XOR shift. It then checks every one of the1024 even words against
that table. This includes every alternative transporter and stabilizer.
Together with the previously checked multiplication law, these tests
prove the reconstruction is well-defined and equivariant on the full
orbit. There are no additional relations between distinct monomial orbits.
Thus this is a complete basis in the FINITE-subgroup category.

The independent total-index-XOR necessity is also checked for every
allowed pair. It is not used instead of the full stabilizer test.

The results are:

*104720 allowed character/orbit pairs;
*3516144 forbidden pairs, each with a checked exclusion witness;
*107233280 even-word covariance checks;
*per-character dimensions between51 and187.

These numbers describe charge-polynomial spaces, not physical field
multiplicities, A4 matrix counts, or evidence of irreducibility.

## Arithmetic and implementation

All enumeration, characters, signs, witnesses and reconstruction tables
are computed on the GPU using bounded integer indices and signs. No
floating-point arithmetic or charge-vector sampling is involved.
Host work consists of IO, byte addressing, launching, compiling and hashes.
Input index/permutation ranges are gated before dependent launches.

Every kernel has checked zero shared memory. Arrays have unique writers
except atomic counters and dimension totals. The final gate checks the
complete allowed/forbidden partition, every witness and the exact count
of all required covariance checks. Full memcheck, synccheck and four-mode
report/payload replay are required by the runner.

Q4ORBIT1 exports Stats,2048 dimension counts, witnesses[2048,1768]
(int16, sentinel-1 means allowed), signed transport[2048,52360](int8,
zero for forbidden orbits), and one XOR shift per monomial. The actual
monomials and canonical indices remain bound to CHGORBT1. A coefficient
on an allowed canonical monomial extends by its table sign; a forbidden
coefficient is zero. No A4 operator array is present in this payload.
