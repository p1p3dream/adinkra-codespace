# Audit of the canonical same-weight fermion copy

September 13, 2026. Exact consequence of the already certified block
identities. No new GPU execution is required for this argument.

## Fixed conventions and all eight closure blocks

Write S(a,b)=a_alpha b_beta+a_beta b_alpha and w=2B_alpha,beta(p).
The old and793-seed identities are

S(b,f)=w I_B0,   S(f,b)+S(l,m)=w I_F0.

Here B0 has dimension175 and F0 dimension320 at the canonical nonzero
momentum gauge quotient. Add Y0 identified with F0 at that quotient level,
and freeze r=-b, t=l. Leave s:B0->Y0 and n:Y0->X arbitrary degree-one maps.
The two odd blocks are

```
Q_(boson<-fermion) = [[b,-b], [m,n]],
Q_(fermion<-boson) = [[f,l], [s,l]].
```

The complete anticommutator residuals, after subtracting translation on
diagonal blocks, are:

| Block | Residual |
| --- | --- |
|B0<-B0 | -S(b,s) |
|B0<-X |0 |
|X<-B0 |S(m,f)+S(n,s) |
|X<-X |S(m+n,l)-w I_X |
|F0<-F0 |0 |
|F0<-Y0 |-S(f,b)+S(l,n) |
|Y0<-F0 |S(s,b)+S(l,m) |
|Y0<-Y0 |-S(s,b)+S(l,n)-w I_F0 |

Thus BX cancellation is real, but does not establish closure of the new
fermions. For example s=0,n=-m leaves XX=-w I_X, FY=-w I_F0,
YF=S(l,m), and YY=-S(l,m)-w I_F0, as well as XB=S(m,f).

## Exact obstruction independent of every coefficient in s and n

Fix any nonisotropic charge q at a nonnull momentum and put beta=B(q,q).
Then beta is nonzero and the existing identities imply

```
b f=beta I_175,
f b+l m=beta I_320.
```

Consequently b is surjective and ker b has dimension145. For v in ker b,
the diagonal Y0<-F0 residual is

```
2(s b+l m)v = 2 beta v.
```

It is nonzero for every nonzero v in that145-dimensional space, regardless
of s. Therefore no s,n can complete this frozen r=-b,t=l factorization.
This is stronger than observing unequal total boson/fermion counts: it
locates an unavoidable mixed block and gives an exact test subspace.

A nonisotropic charge exists because the generic translation form is
nondegenerate; it need not be one of the original coordinate charges.
All preceding identities are polynomial in charge, so this choice does
not require a new momentum or charge sampling assumption.

Adding further fermions Y1 alone cannot repair this block. A product of
two odd maps from F0 to Y0 factors through bosonic intermediate spaces,
so extra fermion columns/rows do not enter it while the existing blocks
are frozen. One must change the factorization or introduce new bosonic
intermediates. In the latter case at least145 additional bosonic
coordinates are required for this one diagonal equation. This is not a
sharp global auxiliary count or a classification of all constructions.

## A concrete next factor, with its new defects exposed

Add a bosonic copy Z=X and freeze

```
Q_(Y0<-Z)=-l,   Q_(Z<-F0)=m,   Q_(F0<-Z)=0,   s=0.
```

The two Y0<-F0 paths through X and Z cancel exactly for every charge pair.
Old F0<-F0 closure remains unchanged. Leave k:Y0->Z degree one, so

```
Q_(boson<-fermion) = [[b,-b], [m,n], [m,k]],
Q_(fermion<-boson) = [[f,l,0], [0,l,-l]].
```

All13 residual blocks are now:

| Block | Residual |
| --- | --- |
|B0<-B0 |0 |
|B0<-X |0 |
|B0<-Z |S(b,l) |
|X<-B0 |S(m,f) |
|X<-X |S(m+n,l)-w I_X |
|X<-Z |-S(n,l) |
|Z<-B0 |S(m,f) |
|Z<-X |S(m+k,l) |
|Z<-Z |-S(k,l)-w I_Z |
|F0<-F0 |0 |
|F0<-Y0 |-S(f,b)+S(l,n) |
|Y0<-F0 |0 |
|Y0<-Y0 |S(l,n-k)-w I_F0 |

In particular the earlier BX residual has moved to B0<-Z. It has not
vanished from the full construction. This is a concrete tower factor,
not a purported finite completion.

Set k=-m and v=m+n. Then the remaining two fermionic blocks both reduce
exactly to the one linear equation

```
S(l,v)=w I_F0.
```

If solved, it would close all four fermionic blocks for this enlarged
bounded step. The seven displayed potentially nonzero bosonic blocks
would still need their own completion; the B0<-Z defect remains.

## Next uncomputed linear coupling class

A gauge-invariant degree-one v on a full vector-spinor potential factors
through its curl C_ij=p_i psi_j-p_j psi_i. This follows directly by writing
v=A^ij p_i psi_j: annihilation of p_j epsilon for all p forces A^(ij)=0.

For a p-form output the constant Lorentz contractions of the charge
spinor with this curl use gamma form ranks p-2,p,p+2 when allowed, with
rank6 replaced by its rank5 Clifford dual in11D. They are the exterior,
one-contraction and two-contraction channels of Lambda2 tensor Lambda r.
For p=0,1,2,3,4 their respective counts are1,2,3,3,3. On the frozen seed
copies this gives1+2*2+2*3+2*3+3=20 coefficients.

This specifies a small genuinely uncomputed linear equation, rather than
rerunning the26-coefficient Euler-factor solve. Restricting v to maps
factoring through the Euler operator cannot solve it: those maps vanish
on physical null fermions, whereas some null supercharges have nonzero
translation on that physical space. Curl-based maps need not vanish there.

No20-channel producer or solution is claimed by this note. Independence
and conventions of the actual gamma contractions must be checked in its
own frozen implementation before a completeness or solution claim.

## Source and locality boundary

Y0=F0 denotes a copy of the full gravitino gauge quotient, not an automatic
identification with the Lorentz gamma-traceless320. Their null comparison
misses16 directions, as the existing gamma-trace obstruction explains.
An unrestricted local copy is naturally a vector-spinor potential with
its gauge map, not merely a bare320 label in a scalar theta inventory.

The source theta17/15 candidate320 channels and derivative dressings can
supply candidate pieces, but their actual source joins are still required.
Adding the formal copies above does not construct those maps, algebraically
eliminate auxiliaries or give off-shell scalar irreducibility.

## An independent unavoidable XX deficit

Even if S(l,v)=w I_F0 is solved, the diagonal XX product is v l. For
one nonisotropic charge its rank is at most320, whereas translation on
X has rank793. The added Z copy does not add a new fermionic intermediate
between X and itself. Thus additional fermions with genuinely new X
couplings, or changed couplings, are unavoidable. The proposed20-channel
solve is only one necessary layer of the allowed tower.
