# Cubic-preserving homogeneous variation moves the quartic scalar

Scope: the saved 9+23 rational closed second corrections on the
factorized Cartan branch, with the common first correction unchanged.
This is a dual-channel calculation and uses the frozen equivariant
extension of U. It contains no evaluation of the particular-solution
constant and no full graph transpose.

Use the single cubic dual Y3 with input X=P_K(p tensor y), where
y=p-flat wedge a and K=3003. Its highest coefficient is normalized
by setting the first surviving remainder modulo boundaries,
mask 21598208, to +1. This same literal Y3 is used in both channels.
For the odd cochains use c(H)=Tr(t H Y3)=-Tr(H tY3) and
d(H)=Tr(H tU).

## Relating the dual maps to the same unit input

Let j3 be the metric adjoint of contraction V tensor Lambda4 to
Lambda3, and j5 the adjoint of wedge. Then
P_K=1-j5 wedge/5-j3 contraction/8. Define the intertwiner
B(v tensor a)=sum_i e_i tensor P_K(v tensor (e^i wedge a)).
The 330 and 1430 each occur once in V tensor K, as checked with the
signed Weyl alternant for the eleven weights of V. At the actual
unit input T=p tensor a,
B^*(p tensor P_K(p tensor y))=(7/8)T.
The scalars B^*B on the 330 and 1430 are 91/40 and 63/8.
Their source norms are respectively 1/4 and 3/4. These identities
were also checked on the literal eight signed terms of T, using
p=-raw e0 and the frozen a. Thus the two projections of
p tensor P_K(p tensor y) are B(T_330) times 5/13 and B(T_1430)
times 1/9; there is no independent choice of input in either channel.

The d map includes the contribution (1/8) t U(j3(a)), not just the
K component. U on K and j3 is the exact signed highest input used
in the frozen tU. The top lambda coefficient of actual t is -1
on the six indicated positive/zero-momentum theta slots in the
signed split frame. Both cochain products use left exterior wedge.
The saved homogeneous directions remain the original 9+23 basis
and all pairings use the same invariant graph-socle scale.

## Exact dual comparison and minor

Each column below is at lambda^3 theta^7. On each of the two
genuine highest-coefficient frames I used only the fixed cubic and
quartic dual columns, not a homology rank panel. All outgoing
highest equations and closure checks passed. Solving the actual
incoming deletion conditions over Q gave:

| source | condition for alpha C + beta D to be a boundary | saved primitive |
| --- | --- | ---: |
| 330 | alpha + (741/20) beta = 0 | 18742 coefficients |
| 1430 | alpha + (97/4) beta = 0 | 12134 coefficients |

The two primitives are for D minus the indicated multiple of C.
Their full highest-frame equations and literal deletion were
checked, and deletion was separately rechecked from the saved
files. Thus both C classes are nonzero, and the two slopes differ.

The known perfect rational equivariant socle pairing identifies
each nonzero dual C class with a nonzero functional on the
corresponding rational span of saved homogeneous cochains. The
unit projections have nonzero invariant norms, so this conclusion
applies to the frozen input, not just a highest null probe. Choose
a rational direction with c=1 in each span, denoted H_330 and
H_1430. These are normalization-defined directions in the saved
spans, not coefficient vectors computed by a primal trace. The
two exact columns on them are (1,741/20) and (1,97/4), giving

    det = 97/4 - 741/20 = -64/5.

In particular H_1430-H_330 keeps the cubic condition and changes
the remaining quartic scalar by -64/5. After imposing the cubic
condition one may choose a rational coefficient of this variation
to cancel the only remaining quartic scalar, whatever its
particular value. This proves existence on the factorized Cartan
branch under the archived one-scalar screen, not a value of the
unmodified scalar or coefficients of the final correcting field.
With the previously verified vanishing of higher obstruction
spaces, this also gives existence of a polynomial Cartan primitive
on that branch. No selected-117, carrier, or off-shell conclusion.

## SHA-256

```
f5ae4fc3ffd24755f7ff82b13694ddfd45a7f41d0759defd5667508a4e962494  dual_channels.py
b149babb6d03de82c063b5039dd23bbf0325145b015244d642b58322debc0f90  projection_control.py
d07af87e09a07423b45e2ecba78221b074e337d4a5f065c0e0a5970e9190629f  projection-control.json
ecd20bf016a68e16217848d4c2863c7eeb157faf754727cfe7eb10984ccd26d1  boundary_compare.py
bcb8f6ec967213870560cdc0df6d4f781b663f0fc5ee223bd780cd2853efcfec  minor_receipt.py
8b260f842ea8972848b1fd699da1ad19c3002736a3ef5d2997ef8a7e29ab8193  dual-330.json
c8e8b4aed03e642192a9e80671ab27c51bed61e29876796d413e9736b123b31b  dual-1430.json
568e890bda24b4accbfc22e16ab47ac2acfec36983c35c4de7cb9c567b6a08dd  relations-330.json
cf0e5659dd85512152bd799e01c2d3d553c37da7172aaad87f60db5e17e43a82  relations-1430.json
466b37b692c980f413913c699a519c519f27323dc1931af15fa47c11fd436c1f  minor.json
```
