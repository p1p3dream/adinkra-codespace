# Independent review of the two single117 character bounds

**Result:** No error found in [CHARACTER117](CHARACTER117.md) at the
character level. The two optima are 58,672 and 586,663, and cannot
coincide. They are conditional necessary bounds, not fibre measurements.

## A. Contract

Assume a finite Spin-covariant field module modulo gauge at the origin,
in characteristic zero, with the specified generic character. Use the
minimal free cover and regular scalar rows in
[INVISIBLE117](INVISIBLE117.md), not a quotient-valued equation.
The closed generator space splits as A plus K, with K the common
kernel of those rows. A finite stack has an invertible minor on A:
it has full column rank there at zero, so that minor remains a unit
on a formal line. Consequently a relation **image** on the line with
zero K projection is zero. This says nothing about injectivity of
tensoring the inclusion of the relations.

Over the Laurent field of a generic direction, the specialized cover
still surjects, with relation image g. By [GAUGE-JUMP](GAUGE-JUMP.md)
its dimension is closed generator dimension minus generic rank, also
the incoming rank loss for free component slots. With R restriction
from B5 to D5 and a,k the characters of A,K, we therefore have

    R(a+k) = H+g,    0 <= g <= Rk,    r = Rk-g,    Ra = H-r.

These are coefficient inequalities by semisimplicity. Sign grouping
is valid since H and all restrictions are sign symmetric, hence so
are g and r. In particular r is supported on H. Sufficiency for an
actual module is not assumed.

## B. Upstream and independent reconstruction

The [marked carrier](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
supplies one copy of each 560, not 25 copies. This identification is
an input, not a new verification of the pinned witness. All labels
below are doubled, with a,b denoting 10,11 in compact labels.

The [new reader](char117_review.rs) constructs the weight polynomial

    X = (S+ + S-) (exterior^2 V10 - V10).

This is a testable way to supply the two 560s: the 32 spin weights
times the difference of the unordered vector-weight pairs and the ten
vector weights have total dimension 32(45-10). D5 coefficient extraction
gives just 33111 with coefficient one in the grouped convention.
The exterior factor E comes from walking all subsets of the 16 positive
chirality weights in Gray order. The other chirality negates those
weights, so complementation and their zero total give the same E.
This also proves full signed permutation symmetry.

Convolve the torus weights of E and X. Their coordinate bounds are
8 and 3, so there is no support beyond 11. Extract h and H **separately**
by summing the weight multiplicity at y+rho-w(rho) with determinant
sign over 3,840 B5 or 1,920 D5 terms. For D5 the zero coordinate of
rho absorbs the sign parity; the two last signs are not added.
The reader checks Rh=H, 113 nonzero virtual B5 coefficients, 124
grouped D5 types, and dimension 73,400,320 both ways. Dimensions
come from successive interlacings down to Spin(2), doubling only
nonzero last-sign pairs on the even orthogonal side.

There is a short independent proof of the claimed inverse L. For a
B5 column x the interlacing intervals are [x(i+1),x(i)], with the
last lower endpoint the parity minimum, all in steps of two. They
already enforce dominance. Thus (LR)(y,x) factors into differences
of interval indicators evaluated at y(i) and y(i)+2. Starting at the
last interval, the only nonzero choice is y(5)=x(5). Inducting
backwards, dominance excludes the other possible endpoint
y(i)=x(i+1)-2. Only y=x survives, with product one. Opposite parities
give zero. The finite matrices at each height cap are square.

## C. Certificate execution and boundary checks

* **Gauge.** On all 924 columns through 13 the reader checks LR=I
  and L-transpose q no greater than grouped dimension. Higher columns
  have zero price by the two-step support of L. Thus
  dim g >= q.Lg >= -q.h = 58,672. The displayed g attains it:
  p=h+Lg is nonnegative and Rp=H+g, so take k=p and a=0.
  Exactly the nine q labels are tight. Equality kills those same
  nine rows of p; the corresponding submatrix of L is unit triangular
  in lexicographic order. Hence this g is forced.
* **Top cut.** At height 10 the four positive h rows are a4000,
  a4200, a4220, a4222, one each; a0000 has coefficient -1.
  If r misses the top cut, Lr vanishes on all four rows, since even
  support stops at 10 and the shifts never decrease the second
  coordinate. Their restriction forces one a0000 while H has zero.
  This contradicts Ra <= H.
* **Visibility.** For each other row set J, a>=0 gives
  (-sum of L rows in J).r >= -sum of h in J. Taking the positive
  part **after summing** can only increase the left side. The five
  deficits are 3,1,1,1,1. Adding the top cut gives a nonnegative price
  on H and total required charge
  3(275)+4290+28314+4224+457600+91410 = 586,663.
  Because r <= Rk, pricing every restriction suffices. The code
  checks 924 B5 types, including all 504 through parity caps 10,11.
  Beyond a cap, a second coordinate exceeding it excludes all charged
  columns. Otherwise clipping the first coordinate to the cap preserves
  the charged columns and strictly lowers dimension by the positive
  Weyl factors involving that coordinate. No further tight type occurs.
* **Attainment and conflict.** One of each of the six detected tight
  types, with the r transcribed from [the proposed witness](ten_117_primal.rs),
  passes r <= Rk, r <= H, a=h-Lr >= 0 and Ra=H-r. Here d=97,524.
  At the K minimum only tight types can occur. Of these, only b3111
  supplies 31111, once; its dimension 457,600 permits at most one
  copy. Gauge equality needs two, contradicting g <= Rk.

Replay from this directory (rustc 1.94.1; no external data files,
solver imports or physical probes):

```sh
set -e
dir=$(mktemp -d)
rustc --edition 2021 -O -C overflow-checks=on char117_review.rs -o "$dir/check"
"$dir/check" > "$dir/out"
cmp "$dir/out" char117_review.log
```

SHA-256 of reviewed inputs, independent source and [stdout](char117_review.log):

```text
680b8fd2b0c5efe9d4d621a6fc5d9073b6d88d801d6420fbedf42bdd93d5f219  CHARACTER117.md
6a810061f0158a6fc0c741c6feed301562ecc6367af4806cb0d860bdf07f5792  GAUGE-JUMP.md
2caab69cc0436ecc9ac227bbf722b7a23d29e39a9ab62986483be53a86451da5  INVISIBLE117.md
bf109f72591a4ce4e637f326baee6ff06550b43a06fd6253f1ebef0860e37ff1  ../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md
543953daaefd910514987c0ec844f5063cda8bc40177be147c1a0e2efce815c6  ten_117_primal.rs
088062dfbc5edb6fdc9a6351cdaffebb4660605e775880f50256eab715a28060  char117_review.rs
f87ec89ee9aba3941ab10e21578d931d497531c5bc9ceebbe52e22eebf8c59ec  char117_review.log
```
