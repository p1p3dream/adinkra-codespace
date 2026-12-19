# Exact contraction arrow and surviving copy combinations

Seal: `b71152e03d0954c6e79c8251813ab89fde5a16f7e343566960e5ba6eb8bb9c30`.
All41 direct bindings passed after sync. Four GPU modes took
1.079/8.893/3.206/1.059 seconds. Both targets have signed normalization divisor
-1; their independent minor is-420.

```
C = [ 187200 -35280000      0  0       0 ]
    [      0         0  -1008  0  -64800 ].
```

Rank2, denominator1. All807160 complete coefficient checks,2379005 output
raising coordinates,951602 target raising coordinates and10240 defining
charge-metric identities pass. The literal mutation is detected.

Together with the wedge matrix W, the stacked map has rank3. Indeed,
C_row1=(4/3)(W_row2+4W_row1), and rows W_row1,C_row1,C_row2 have nonzero
three-column determinant -187200*1008*86400 on columns1,3,5. Their common
kernel is exactly

```
k=(2450,13,0,0,0), e4=(0,0,0,1,0).
```

Neither channel detects copy4. C detects the formerly surviving third W-kernel
vector (0,0,150,0,7), with second output coordinate-604800.

The kernels of W and C are distinct3-dimensional subspaces with2-dimensional
intersection. Simultaneous equations YW=WX and ZC=CX therefore allow a
15-dimensional endomorphism algebra: in the decomposition intersection2,
W-only1,C-only1,complement1, the allowed source-column dimensions are2,2,3,3,5.
Both target endomorphisms are uniquely determined because their arrows are
surjective. Many idempotents remain; this is not a splitting or irreducibility
certificate.
