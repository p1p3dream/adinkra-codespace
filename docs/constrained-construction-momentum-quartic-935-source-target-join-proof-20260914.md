# Exact factorized 935 source-target join

This receipt closes the finite representation join authorized by the frozen
quartic gate. It does not construct the global momentum coefficient tensor.

## Exact path-agreement argument

The harmonic source `H4` is the irreducible highest-weight module
`L(4,0,0,0,0)`: it is the 935-dimensional trace kernel in `Sym^4(V)`. The
sealed source action proves the trace is equivariant and has rank 66, so the
kernel has dimension 935.

The direct degree-8 target raising kernel is one-dimensional at doubled weight
`(8,0,0,0,0)`. Its primitive vector is highest and nonzero. The separately
bound character inventory identifies its generated target summand as the
multiplicity-one 935-dimensional `L(4,0,0,0,0)`. The corrected derivative
basis action is the transported action

```
rho_D(x) = Lambda8(C) rho_formal(x) Lambda8(C)^-1.
```

Therefore the assignment from the literal source highest vector to the
primitive corrected-D target highest vector extends uniquely to a nonzero map
between two copies of the same irreducible highest-weight module. It is an
isomorphism. For every enveloping-algebra word `u`,

```
phi(u s0) = u phi(s0) = u t0.
```

Consequently a linear relation among any collection of source PBW words holds
if and only if the same relation holds among the corresponding target words.
This proves both directions of the frozen path-agreement requirement exactly.
It is not a dimension-only inference: it uses the exact highest relations,
irreducibility of both identified summands, and the unique highest-vector map.

The source transport gate selected 935 primary PBW words and proved their
source rank is 935 modulo both 1,000,000,007 and 1,000,000,009. By the
isomorphism, the same 935 words form a target basis. The exported parent,
root, and depth arrays specify this shared PBW basis, with maximum depth 40.

## Independent scalar pin

Let `F_e1` be the short-root lowering from highest weight to doubled weight
zero, and let `C_D5` be the compact Spin(10) Casimir used by the independent
normalization route. Define

```
U = (C_D5 - 48)(C_D5 - 20) F_e1^4.
```

The join producer evaluates both sides without intermediate primitive
normalization. Exact GPU arithmetic gives

```
U s0 = 4608 STF(z^4),
U t0 =  768 SCALP4S1.
```

Thus the map pinned by `STF(z^4) -> SCALP4S1` is `6 phi`. In the shared 935
primary PBW bases, the actual compressed join matrix is

```
J_PBW = 6 I_935.
```

It has 935 nonzero entries. The factorized raw map is `T J_PBW A^-1`, where
`A` and `T` are the source and target PBW column embeddings. No dense
10,518,300-row exterior matrix and no dense 935-square allocation is made.

## Executed checks and mutations

The GPU producer replays all 1,001 source factor coordinates, all 27,640 target
factor coordinates, all 198 nonzero formal-to-corrected seed terms, and all
935 path-tree records. It also executes and detects:

1. a sign flip in one source short-root contribution;
2. deletion of one nonzero target lowering contribution;
3. a one-unit `z^4` trace contamination across all 66 trace rows;
4. factor-two and global-sign normalization mutations across all 27,640 target
   coordinates.

The output is a sparse COO diagonal plus the full PBW parent/root/depth tree.
It is the finite 935 join only. It makes no global `B(D,p)`, presentation,
origin, Tor, or free-resolution claim.
