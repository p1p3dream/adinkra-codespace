# Exact q2 30001 pure-gauge source export

The first nonnull pure-gauge input at second momentum order is `p^3 tensor epsilon` in `Sym^3(V) tensor S32`. Its `30001` projection is nonzero. With `X=Gamma(x)` and `D=Gamma dot partial_x`, the exact monogenic projector is

```
P h = h - X D h/15 - X^2 D^2 h/30 + X^3 D^3 h/390.
```

For `h=(z dot x)^3 e0`, evaluation at `x=t z` with `z^2=2` gives `(64/13)t^3 e0`. The coefficient of the abstract `z^3 e0` basis vector is therefore `8/13`.

An exact lowering-path solve from the `30001` highest vector `v1^3 e0` reaches a 35-dimensional weight space at doubled weight `(1,1,1,1,1)`. This agrees with the character multiplicity: the full cubic symmetric vector-spinor has 56 coordinates at that weight, and its `00001`, `10001`, and `20001` summands contribute 1, 5, and 15. The five Spin(10) raising equations have a one-dimensional kernel in the resulting 35-dimensional `30001` space. Its primitive 36-term field vector `Y_+` has `z^3 e0` coefficient 5. Hence the projected gauge input is exactly `(8/65)Y_+`.

The saved PBW expression has 31 lowering paths of length 15 and yields `96Y_+` from `v1^3 e0`. For either archived theta21 embedding `K_i`, the exported raw source equals `96K_i(Y_+)`, or **780 times** `K_i P(z^3 e0)`. The full path list and its normalization are in `actual-image-psi-q2-theta21-30001-gauge-pbw.json`.

The opposite chirality is obtained without a second PBW solve. The B5 short-root Weyl element sends `z` to `-z`, `e0` to `e1`, and acts as a signed adjacent-pair permutation on the 32 spinor generators. Equivariance gives `Y_-=-w_5Y_+`. Both exported exterior-source chiralities pass all five exact Spin(10) highest checks. The field-to-D reversal sign at theta21 is `+1`.

| copy | terms per chirality | maximum coefficient | coefficient gcd |
| --- | ---: | ---: | ---: |
| 1 | 60,303 | 4,320 | 16 |
| 2 | 116,743 | 35,520 | 32 |

The two source copies are independent on each chirality, with one-sided exact support witnesses in `actual-image-psi-q2-theta21-30001-gauge-sources.json`. That receipt binds all four `P06PSGH1` payload hashes. `scripts/offshell11/p06_psi_q2_theta21_30001_gauge_export.py` reproduces the payloads from the two exact theta21 kernels.

This is a source export, not an `M_sigma`, `N_old`, `Fhat120`, or gauge-Ward result. Before integer GPU products, the producer must bound its actual assembled matrix maximum. At maximum block size 222, the current `M/N` multiplication guard requires `max_abs(H) <= 2,885,188,950,467`; the exported coefficient bound alone does not prove that guard.
