# Mixed-grade theta14 three-form pointwise diagnostic

**Status: not an admissible local source-lift correction.** The established
scalar-source grading is `theta degree minus twice momentum degree = 16`.
The undressed theta16 maps have grade 16, but a one-momentum theta14 term
has grade 12. The exact cancellations below occur only after setting
`p=z`; they do not define homogeneous source maps, do not imply global
`M_sigma,N_old` identities, and do not establish a constrained-image
three-form bridge. A correctly graded one-momentum term is at theta18.

The two undressed theta16 `00100` source maps fail the `M_sigma,N_old`
membership test in every nonzero constant combination. The exploratory
family used theta degree 14 and one momentum factor. Its pointwise
Lorentz-equivariant source space has three dimensions:

```
V tensor Lambda^3 V = Lambda^2 V (55) + Lambda^4 V (330) + hook (1430)
theta14 multiplicities:             0                 2              1
```

The two `00010` channels are `K_1(p wedge A)` and `K_2(p wedge A)`, where
`K_i` maps the four-form highest vector to the corresponding saved theta14
highest seed. They vanish identically on the old gauge orbit
`A=p wedge lambda2`. Both transverse-highest source vectors were exported
by applying the exact lowering word `F_4 F_3` to their saved seeds.

The `10100` hook channel uses the canonical projector on `V tensor
Lambda^3 V`,

```
P_hook = I - (1/4) w* w - (1/9) c* c,
w(v tensor A) = v wedge A,
c(v tensor A) = i_v A.
```

Here `w*B=sum_i e_i tensor i_{e^i}B`,
`c*C=sum_i e_i tensor (e^i wedge C)`, with the exact invariant weight-basis
metric `<v_i,v_-i>=1` and `<z,z>=2`. The projector was checked to have zero
wedge and contraction on both tested inputs. Its highest vector is
`v1 tensor (v1 wedge v2 wedge v3)`, mapped to the saved theta14 `10100`
seed. An exact abstract PBW solve expresses the projected gauge-highest
input using 11 lowering paths of depth 8 and the projected transverse-highest
input using three paths of depth 5. Applying those paths to the saved seed
exports the complete source vectors at the two tested highest inputs.

At the unit nonnull momentum `p=z`, an RTX 4090 calculation assembled each
source matrix by two independent PBW routes and applied the complete relevant
`M_+`, `M_-`, and `N_old` blocks. The five ordered columns are the two
undressed theta16 maps `J_1,J_2`, the two theta14 four-form corrections
`F_1,F_2`, and the theta14 hook correction `H`. The payload for `H` is
normalized as four times the canonical highest-seed map, so its gauge and
transverse payloads have integral coefficients with a common scale.

For **both** branches, the exact source-membership matrix on the gauge 45
and transverse 120 has rank **3**, hence a two-dimensional kernel. An
integer basis is

```
S_1 = -5 J_1 -20 J_2 +14 F_1,
S_2 =  3 J_1 +12 J_2 + H.
```

Both residuals vanish in all three operator products over 6,127,584 gauge
and 4,919,880 transverse matrix cells. The exact three-row minor is
`-98478191856844800000` for each sign, proving the lower bound 3; the two
full zero vectors prove the upper bound 3. A mutation of the `F_1`
coefficient in `S_1` from 14 to 15 creates eight nonzero transverse cells.
Normal, replay, memcheck, and synccheck reports are byte-identical, and both
sanitizers report zero errors.

This is only a **mixed-grade reference-momentum identity**. Spin(10)
equivariance covers all 165 field coordinates at `p=z`, but scaling does
not preserve cancellation between the theta16 and `p`-theta14 terms.
Consequently neither `S_1` nor `S_2` is certified as a polynomial map
into `C_sigma`. A separate pointwise `Fhat120` test found `S_1` zero on
the gauge highest and nonzero on the transverse highest, while `S_2`
has a nonzero gauge image. Those evaluated images do not change this
grading failure. The next admissible test uses the saved theta18
`00010` and `10100` seeds instead.

The GPU producer and four-mode receipt are
`cuda/p06_a3_q1_five_column_v1.cu` and
`a3-q1-five-column-v1/seal.json`.
