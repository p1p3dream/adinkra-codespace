# An explicit1255-coordinate necessary auxiliary coupling

September 13, 2026. Positive construction of one required mixed equation.
This is not full off-shell supersymmetry or a scalar-U irreducibility proof.

**Architecture correction:** the copy/Z implementation in section 5 splits
by the constant change Psi=F-Y, T=X-Z. The new l,V pair is a separate
factor and has not repaired the physical sector. See
`constrained-construction-copy-z-constant-splitting-audit-20260913.md`.

## 1. Smaller positive result extracted from the29-channel screen

Keep the old793 bosonic seed and add only one ordinary five-form462,
with its L2 injection. The resulting space is

```
X' = 1 + 2 Lambda1 + 2 Lambda2 + 2 Lambda3 + Lambda4 + Lambda5,
dim X' = 1255.
```

The added four-form L1 and five-form L1 channels tested in the screen are
not needed in the exported solution. Thus2047 is the tested upper seed,
not the size of the positive witness below.

For every copy use the existing injections

```
(L1_alpha A)_a = Gamma_a sum_I Gamma^I e_alpha A_I,
(L2_alpha A)_a = sum_(I contains a) (-1)^pos(a,I)
                       Gamma^(I without a) e_alpha A_I.
```

Here ordered form tuples are summed once. The added five-form uses L2
only. This is the invariant contraction of i_a A with Gamma4. Its free
index is the vector-spinor index a, so it is a full Lorentz-covariant
map, not merely an identification of Spin(10) form components.

## 2. Exact V coefficients

Let C_ab=p_a psi_b-p_b psi_a on the full vector-spinor potential. For a
p-form output tuple I define three curl channels T_minus,T_zero,T_plus.
They are precisely the frozen wedge, one-contraction and two-contraction
channels in the curl20/curl29 gate documents and producer:

- T_minus: sum over pairs a<b in I of the shuffle-signed
  bar(e_beta) Gamma_(I without a,b) C_ab;
- T_zero: sum over a in I and c of
  (-1)^pos(a,I) bar(e_beta) Gamma_[(I without a),^c] C_ca;
- T_plus: sum over c<d of bar(e_beta) Gamma_[I,^c,^d] C_cd.

Brackets denote fully antisymmetric gamma words, with lower output
indices and upper contracted indices. They are not ordinary gamma
products with the contraction terms left in place. Channels with too
few output indices are absent. These definitions include the exact
ordered-component normalization, with no implicit factorial.

The following table gives8 times V's coefficients in the order
(T_minus,T_zero,T_plus):

| Form degree | Copy injection |8V coefficients |
| --- | --- | --- |
|0 |L1 |(-,-,-10) |
|1 |L1 |(-,4,-4) |
|1 |L2 |(-,-1,2) |
|2 |L1 |(-6,-1,-2) |
|2 |L2 |(-6,5,6) |
|3 |L1 |(0,1,0) |
|3 |L2 |(2,1,-2) |
|4 |L2 |(0,1,0) |
|5 |L2 |(0,1,0) |

With l the direct sum of these constant injections, the complete matrix
identity is

```
l_alpha V_beta+l_beta V_alpha=2B_alpha,beta(p) I_F0
```

on the full gravitino gauge quotient. No Euler equation is imposed.
The new five-form coupling is particularly simple: V5=T_zero/8.

## 3. From the timelike coefficient witness to locality modulo gauge

The device checks every ordered charge pair and every input/output
coordinate of the320-dimensional timelike gauge quotient. Before taking
that quotient, all displayed maps are covariant polynomial tensor maps,
l is constant, and V is linear in momentum. V kills ordinary gravitino
gauge because it factors through the curl.

The difference between the two sides on a full potential is therefore
pure gauge at the timelike representative. Wedge its vector index with
p. The resulting homogeneous polynomial identity transports to the open
nonnull timelike cone by covariance and scaling, hence is identically
zero. Degreewise Koszul exactness for the polynomial momentum coordinates
then gives an ambient polynomial gauge factor. In this degree it has
constant coefficients multiplying p. This argument introduces no inverse
p0 or p^2, and does not assert an identity without the ordinary gauge
remainder on unconstrained potential entries.

## 4. What is required within the tested form span

The full29-column coefficient matrix has exact rank20. Its nine rational
kernel vectors are independent and exhaust its kernel. Together with the
particular solution they parameterize every solution in that tested span.
Only one kernel vector changes the three L2 five-form coefficients. They
therefore have the form

```
(-t, 1/8-t, t).
```

They cannot all vanish. Consequently an L2 five-form contribution is
necessary in this fixed injection basis even when the added L1 four-form
and L1 five-form are allowed. No universal minimality among other tensor
representations or changed old laws is claimed. Changing basis among
five-form copies can change the displayed injection labels.

## 5. Embed this coupling into the audited copy/Z step

Extend the old map m by zero on the new five-form and retain the extended
l. The old identity S(f,b)+S(l,m)=w I_F0 is unchanged. Introduce Y0 as a
same-weight copy of the gravitino gauge quotient and Z as a copy of X'.
Set

```
s=0,   r=-b,   t=l,
v=V,   n=V-m,   k=-m,
Q_(Y0<-Z)=-l,   Q_(Z<-F0)=m,   Q_(F0<-Z)=0.
```

Then all four fermionic anticommutator blocks close. This follows by
substitution into the full block audit: the only remaining FY and YY
expressions are S(l,V)-w I_F0, now exactly zero.

The bosonic residuals are still:

| Block | Residual |
| --- | --- |
|B0<-B0 |0 |
|B0<-X' |0 |
|B0<-Z |S(b,l) |
|X'<-B0 |S(m,f) |
|X'<-X' |S(V,l)-w I_X' |
|X'<-Z |S(m,l)-S(V,l) |
|Z<-B0 |S(m,f) |
|Z<-X' |0 |
|Z<-Z |S(m,l)-w I_Z |

This target-only step has2685 bosonic and640 fermionic gauge-quotient
coordinates. The XX diagonal cannot close: V l factors through320
coordinates while I_X' has rank1255 for a nonisotropic charge. Further
fermionic intermediates or changed couplings are unavoidable. Closing
all fermionic blocks is a genuine partial construction, not closure of
this whole multiplet or an auxiliary elimination theorem.

## 6. Engineering and ordinary-scalar source requirement

With h,A of engineering dimension0 and psi of dimension1/2, the added
five-form has dimension1 because it enters Q psi with no derivative.
Its V map has one derivative, consistent with Q acting on this boson.
With the source graviton at theta16, the same source rule remains

```
theta degree n + 2*(momentum degree q) = 18.
```

The declared scalar inventory has no bare five-form00002 at theta18,
but at theta16 has00002 once,00010 twice and10002 hooks4290 three times.
Thus a bare naming identification is unavailable; derivative-dressed
source extraction is required. The first-order contraction of a4290
hook is a concrete candidate, being pursued separately. It does not
follow from the target coupling that its theta/source normalization or
shared supersymmetry embedding has already been constructed.

Y0 denotes a full vector-spinor gauge quotient. It must not be confused
with the Lorentz gamma-traceless320 merely because the dimensions agree.
Its own scalar source maps and gauge comparison remain obligations.

## 7. Exact receipts

The29-column screen has rank20 and augmented rank20. Its positive
candidate and all nine rational kernel relations pass1048576000 full
matrix entries. All950272 independent sampled int64 dots pass. Both
coefficient and augmented minors are independently checked at three
primes; no modular sample is used as a rank upper bound.

All four modes pass with identical report and payload:
normal1.141s, memcheck13.629s, synccheck6.489s, replay1.100s.
Both-host seal:
`results/constrained_construction_curl29_v1/sealed_report.json`
SHA256`9d58614cf96a30feab2ee7ac0b348432964cc365f64e646951d89454b062e33a`.
All24 input/artifact records were verified locally after retrieval.
