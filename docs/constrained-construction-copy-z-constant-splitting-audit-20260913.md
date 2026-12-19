# The copy/Z partial construction splits by a constant projector

September 13, 2026. Exact bounded architecture audit.

## Conclusion

The existing copy/Z presentation is a direct sum of two systems of
linear transformation laws. It has not repaired the original physical
sector's bosonic supersymmetry defect. The positive l,V coupling is a
separate factor. Both factors still fail full supersymmetry closure.

This is an exact statement about the constructed target-only laws. It
is not a splitting theorem for ordinary scalar U, because the required
scalar embeddings and their compatibility have not been constructed.

## Fixed maps

Write B=B0, X=X', Y=Y0 and use Z as the independent copy of X'. The
previously frozen maps, with V the positive coupling, are

```
Q B = b F - b Y,
Q X = m F + (V-m) Y,
Q Z = m F - m Y,
Q F = f B + l X,
Q Y = l X - l Z.
```

Each symbol has a charge index alpha; the following identities hold
separately for every alpha. They do not require any anticommutator
identity, nonzero momentum, field equation, or gauge-fixing denominator.

## Constant change of variables

Set

```
Psi = F-Y,     T = X-Z.
```

The inverse is F=Psi+Y and X=T+Z. All changes preserve parity and
engineering degree and have constant integer coefficients. The laws
become

```
Physical factor (B,Z | Psi):
  Q B   = b Psi,
  Q Z   = m Psi,
  Q Psi = f B + l Z.

Separate factor (T | Y):
  Q T = V Y,
  Q Y = l T.
```

There is no transformation between the two factors. This proves the
splitting directly, before invoking the checked identities for f,b,l,m,V.

## Explicit projector

On the original coordinates define

```
P_B(B,X,Z) = (B,Z,Z),
P_F(F,Y)   = (F-Y,0).
```

Applying P twice gives exactly the same expressions, so P squared=P.
The image is the physical factor X=Z, Y=0. The complementary image is
B=Z=0, F=Y, with X=T. Both have positive dimension.

For example, P Q on the bosonic coordinates is

```
(b(F-Y), m(F-Y), m(F-Y)),
```

which is Q P. On the fermionic coordinates both P Q and Q P give

```
(f B + l Z, 0).
```

Therefore [P,Q_alpha]=0 exactly for every alpha. This is a nontrivial
constant, local, degree-preserving even projector on the current linear
operator system. Since that system is not yet a supersymmetry module,
it must not be advertised as a supersymmetry decomposition certificate
for a completed off-shell representation.

## Where the defects actually live

Let S(a,b)=a_alpha b_beta+a_beta b_alpha and
w=2 B_alpha,beta(p). In the physical factor the bosonic residual is

```
[ 0          S(b,l)             ]
[ S(m,f)     S(m,l)-w I_Z       ],
```

while its fermionic residual is zero by the saved Euler-factor identity.
Thus all original physical-sector defects remain. The new five-form in
Z has m component zero. Setting that five-form to zero gives an invariant
subspace of the transformation laws and recovers the original 793 seed.
Including it does not alter the old component defects.

In the separate factor the fermionic residual is zero by the positive
identity S(l,V)=w I_Y. Its bosonic residual is S(V,l)-w I_T. This remains
nonzero, as already forced by a nonisotropic single-charge rank bound.
The previous table of mixed residuals in X,Z coordinates is simply these
two block residuals expressed in a nondiagonal basis.

The dimensions are 1430|320 for the enlarged physical factor and
1255|320 for the separate factor, totaling the previously recorded
2685|640. Neither reaches the existing generic off-shell minimum of
32768 per parity.

## Consequences for the next construction decision

1. Keep the exact l,V factor and the three constant spinor syzygies as
   reusable operator data. Their certified identities remain valid.
2. Do not count the copy/Z doubling as a repair of the physical sector
   or as progress toward an irreducible combined target.
3. Do not automatically enlarge the separate factor while leaving the
   physical residual S(b,l),S(m,f),S(m,l)-w untouched.
4. A next completion must explicitly couple the two factors by new laws
   that break this projector, or return directly to the physical factor
   with a different auxiliary architecture.
5. Independent scalar source copies cannot be assumed available merely
   because this target-coordinate doubling is algebraically possible.

No GPU run is needed for this audit: these are symbolic block identities
with coefficients 0,1,-1, valid for arbitrary underlying operators.
