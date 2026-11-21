# Explicit complete higher gauge resolution of the physical four-form sector

September 12, 2026. This is an on-shell R-free resolution of M_G, not an
off-shell supergravity formulation and not the resolution of the original
scalar prepotential source.

## 1. Every differential in one formula

Use T=k[p_0,...,p_10], q=p^2 and R=T/(q), in characteristic zero.
Let epsilon=p wedge, iota=contraction by p raised with the metric,
and D=epsilon+iota on the exterior algebra of the eleven-dimensional
vector space V. Then D^2=q over T.

Define finite-dimensional parameter spaces, for every i>=0,

```
B_i = direct_sum Lambda^r V, over 0<=r<=11,
      r congruent to 4+i mod 2, and |r-4|<=i.
```

Let pi_i be projection to these form degrees. The complete complex is

```
... -> R(-4) tensor B_2 -> R(-3) tensor B_1
    -> R(-2) tensor B_0 -> M_G -> 0,

d_i = pi_(i-1) D|B_i, i>=1,
L_0 = epsilon iota|Lambda^4 V.
```

The first map is exactly the earlier gauge map
epsilon:Lambda^3 V -> Lambda^4 V plus
iota:Lambda^5 V -> Lambda^4 V. Subsequent terms have dimensions

```
330, 627, 847, 968, 1013, 1023, 1024, 1024, ... .
```

B_6 is the complete even exterior algebra and B_7 the complete odd
exterior algebra. From d_7 onward the maps are the alternating full
Clifford maps D between these two 1024-dimensional spaces. In particular
the infinite tail is explicitly specified, not just proved to exist.

## 2. Polynomial complex identities

For i>=2, computing over T gives

```
d_(i-1) d_i = q pi_(i-2)|B_i.
```

To justify the projections, any path through a form degree outside B_(i-1)
cannot end in B_(i-2) in one further raising or lowering step. Thus inserting
pi_(i-1) does not change pi_(i-2) D^2. The Clifford identity now applies.

At the augmentation,

```
L_0 d_1(A_3,A_5) = q epsilon A_3,
```

because epsilon iota epsilon=q epsilon and iota^2=0. All compositions
therefore vanish over R. This checks the full polynomial identities, not
just a chosen nonzero null momentum.

## 3. Independence of the constant generator columns

Write d_i=sum_a p_a d_i^a with an orthonormal metric eta_a. If a constant
v=sum_r v_r in B_i satisfies d_i v=0, every d_i^a v is zero. For a form
degree r whose lower neighbor lies in B_(i-1),

```
sum_a eta_a e_a wedge (d_i^a v)_(r-1) = r v_r.
```

The possible v_(r-2) contribution vanishes since e_a wedge e_a=0. The
remaining sum is the usual degree operator. If the lower neighbor is
absent, the upper neighbor is present and

```
sum_a contraction_a (d_i^a v)_(r+1) = (11-r) v_r.
```

Here the possible v_(r+2) contribution vanishes by contraction_a squared
equal to zero. Choose the first expression when available, with r>0,
and otherwise the second. The resulting scalar is always nonzero:
degree zero uses the second expression; degree eleven uses the first.
Thus v=0. This proves constant-column independence for every d_i and
provides explicit degreewise left inverses on those columns.

## 4. Why these are all higher relations

The complete-generation and first-presentation theorems identify the
augmentation target with M_G. The finite-regularity theorem proves that
its minimal R-free resolution is linear and determines every Betti number:

```
beta_R,i=sum_{j>=0} beta_T,i-2j,
beta_T=(330,627,517,341,166,55,11,1).
```

Summing the indicated exterior-power dimensions gives exactly beta_R,i
for every i. It suffices to compare i=0,...,7; from then on both parity
sums are 1024 and both exterior parity spaces are full.

Induct on i in the displayed complex. Once the preceding part is an
exact minimal partial resolution, its next kernel is generated in degree
2+i and has beta_R,i independent generators in that degree. This follows
from the established linear minimal resolution and uniqueness of minimal
free resolutions, not from a pointwise rank count. The image of d_i lies
in that kernel by section 2. Its beta_R,i constant columns are independent
by section 3, so they form the entire minimum-degree kernel space and
generate the whole kernel. This proves the next exactness step.

The periodic tail also has an independent direct exactness proof. If
D_+ v=0 modulo q, lift v to T and write D_+ v=q w. Applying D_- gives
q v=q D_- w, so cancellation of the nonzero polynomial q in the free
T-module gives v=D_- w. Reduction modulo q proves kernel equals image.
The reverse parity is identical. This rules out hidden homology in the
infinite tail without computing additional grades.

All entries of the d_i are linear, so the resolution is minimal over the
graded local ring (R,m). The higher parameter spaces are therefore not
redundant free padding of a shorter resolution.

## 5. Explicit device payload and checks

The GPU constructs the coefficient matrices for d_1,...,d_10. It uses the
exterior basis indexed by eleven-bit masks. For the coefficient of p_a,
the target mask is source XOR (1<<a), with the wedge-order sign multiplied
by eta_a exactly when a is contracted. An entry is retained only when its
source and target lie in the indicated B spaces.

The `G4GAUGE1` binary contains the fixed statistics structure, then the
eleven arrays of 2048 int16 basis indices for B_0,...,B_10, then the ten
arrays of 2048 by 11 `Step` records. A record has int16 target mask,
int8 sign and one reserved zero byte. Absent entries have mask -1 and
sign zero. Both row and column indices are obtained from the corresponding
basis-index arrays; excluded masks have basis index -1. This is a sparse
coefficient representation of actual maps, not a list of dimensions.

The full device checks are:

* 9,598 constant-column reconstruction identities;
* 592,086 quadratic coefficient identities for consecutive maps;
* 179,322 cubic augmentation coefficient identities;
* 22,528 coefficient comparisons for both repeating tail maps;
* 512 failures detected after deliberately reversing time-contraction
  signs in the eighth differential.

Polynomial coefficients are accumulated over unordered monomials, including
all distinct ordered contributions. Every composition path for a fixed
monomial and source has the same possible output mask; no other output
coefficient is omitted. The augmentation checks the precise q epsilon
remainder over T, while the later maps check q times the stated projection.

All numerical construction and coefficient arithmetic execute on the GPU.
The runner binds the incoming 64-suite provenance snapshot, proof files,
source and binary, full memcheck and synccheck, and identical ordinary
replays. The all-degree exactness argument is section 4, not a claim that
sanitizers verify mathematical theorems.

## 6. Scope and next boundary

The complete four-form higher gauge tower is now given by explicit local
polynomial operators. The fermionic and Weyl sectors still have finite
resolution bounds but do not yet have corresponding full exported higher
maps. Extending parameter supersymmetry through all three towers and
constructing a compatible full homotopy action remain separate tasks.
None of this removes the on-shell relation q=0 or supplies an off-shell
auxiliary completion.
