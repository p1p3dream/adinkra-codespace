# Removing a vanishing mass-shell factor from the rank120 operator

Let s=p^2 and retain A=Omega16(D)/256 and E6 from the rank120 preflight.
Define

    H=q^2(q^2-4s)(q^2-16s)(q^2-64s),
    c=(36-1)(36-9)(36-25)(36-49)=-135135.

The exact unit-fibre matrix verifies E6 A = c H A at every coordinate,
with a changed-constant negative control. This also follows from the
complete even-charge support and anticommutation of A with q. H kills
q=0,+/-2,+/-4,+/-8. Odd-charge rows and columns of A vanish. Only q=+/-6
remains, where the four omitted odd-charge factors have product c.
Do not assume A has support only at q=0,+/-6,+/-8; that stronger statement
is neither needed nor asserted.

Homogeneity and Lorentz covariance extend the exact identity globally as

    E6 A = c s^4 H A.

Consequently the originally proposed operator has a removable factor:

    F120 = E6(A+660s^4) = s^4 Fhat120,
    Fhat120 = 660 E6 - 135135 H A.

Fhat120 is still polynomial-local. No inverse differential operator is
used: the displayed expression constructs it directly. Its weighted
D-degree is32, rather than48. At s nonzero its image is the same generic
simple rank120 Clifford image.

The original F120 is identically zero at null momentum. This is a defect
of its chosen polynomial normalization, not a proof that this quotient
route cannot retain massless physics. The meaningful null test is Fhat120,
whose restriction is

    Fhat120|_(s=0) = 660 q^16 - 135135 q^8 A.

No nonzero null rank follows merely by writing that formula. Further
common factors or cancellations must still be checked. The claim here is
removability of s^4, not maximality of that factor or a saturation theorem.

Since the exterior superfield is a finite free module over the momentum
polynomial ring, cancellation of the nonzero scalar s^4 from the proved
identity F120 U(delta h)=0 is valid entry by entry. Therefore the same
trace-inclusive metric gauge identity holds for Fhat120 globally.

The previous identity F120^2=C s^12 F120, C=1320*87178291200, similarly gives

    Fhat120^2=C s^8 Fhat120.

Thus Ghat=C s^8-Fhat satisfies Fhat Ghat=Ghat Fhat=0. Generic exactness
survives; null exactness and a prepotential resolution remain unproved.

The GPU factor gate checks all3140062 matrix cells, finds747372 nonzero
A entries, and detects480 failures when c is changed. All four validation
modes passed. This is a coefficient certificate plus a written extension,
not a huge expanded momentum-coefficient replay.
