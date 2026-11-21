# No homogeneous grade-16 polynomial metric repair of the physical 44

The generic-nonnull metric lift `J_sigma` retains all 55 metric gauge
classes, but its unchanged transverse null 44 has the wrong radical
parity for the physical socle. The immediate question was whether a
homogeneous Lorentz-equivariant polynomial correction, still in the
actual two-constraint source `C_sigma`, could repair that null failure
without changing the old metric domain or target carrier. It cannot
within the declared grade-16 class.

## Complete grade and character preflight

Let the unrestricted tracefree metric input be `H=20000`, dimension
65. A homogeneous source term of momentum degree `d` at the same
combined grade as `J_sigma` must have theta level

```
n - 2d = 16,  so  n = 16 + 2d,  0 <= d <= 8.
```

The first derivative degree `d=1` would require a common channel in
`V tensor H = 10000 + 30000 + 11000` and `Lambda^18 S32`.
The complete sealed level-18 inventory has 16 distinct irreps and
none of these three. Hence **there is no q1 correction at all** in
this category. Degree two at theta20 is the first degree not removed
by this character test; the existing `T(p,p) Omega20` term illustrates
a q2 scalar channel, but it vanishes on transverse 44. No complete
theta20 Hom classification is asserted here.

At the physical-null reference `p=v1`, the transverse screen metric
has boost weight zero. In the sealed regular cyclic source bridge, a
theta-level `n`, momentum-degree `d` insertion has initial radical
PBW degree

```
N0 = (32-n)/2 + d = 8
```

for **every** allowed grade-16 term. This is independent of `d`.
The physical intrinsic scalar generator is in odd radical degrees
`3,5,7,9,11,13`; a direct `N0=8` scalar unit is parity-forbidden.
The finite valuation theorem further says that after one radical
charge or corrected null rotation, the earliest scalar coefficient
is divisible by `s^3`, where `s=p²`; later stabilizer words cannot
lower that valuation. Thus no polynomial combination of grade-16
metric terms has a **unit** physical scalar class in the intrinsic
full-image fiber.

## Exact transverse-highest canary

The saved `SCPGRAV1` theta16 highest is `iota(v1²)`. Apply the exact
first-root lowering twice. The vector-side identity is
`F1²(v1²)=2 v2²`, and `v2²` is a transverse Spin(9) 44 highest at
null `p=v1`. The source-side result has 293,816 nonzero integer
terms, first mask/coefficient `(16728000,-320)`, and maximum absolute
coefficient 2,640. All four Spin(9) raising operators kill it
exactly. Every term has eight radical and eight active spinor labels,
so the concrete source realizes `N0=8` and is nonzero. Changing its
first coefficient by one makes a Spin(9) raising residual nonzero.
The reproducible receipt is
`actual-image-metric-grade16-null-repair-no-go.json`, SHA-256
`58380b9732cb9aa9a21c15d61298b56b88ec4a07de60c419c6812ddb1c6a971d`.

The canary tests the saved `d=0` source independently of the valuation
formula. It does not sample every higher-degree map. Exhaustion of
the polynomial family comes from the exact formula `N0=8` together
with the previously proved finite valuation theorem, not from this
single highest vector.

## Transfer to the actual constrained image

The finite no-go theorem was originally stated for the ordinary
scalar parent and its intrinsic full image `I=Fhat120(U)`. The actual
two-constraint image is `I_sigma=Fhat120(C_sigma)`. The separately
audited isotypic-lattice transfer gives equality of the **complete
scalar Morita isotypic lattices** `I_sigma,1=I_1` over the split
generic-null DVR. In particular, a unit scalar class in
`I_sigma/sI_sigma` remains a unit scalar class in `I/sI`, and the
physical scalar generator is the same line. A correction into
`C_sigma` is also a polynomial insertion into `U`. Were its
Lorentz/supercharge-generated image to contain the physical socle in
`I_sigma/sI_sigma`, its scalar class would contradict the full-parent
valuation theorem. Source constraints and the metric gauge Ward can
only shrink the admissible correction class, not evade that result.

Therefore no homogeneous grade-16 polynomial Lorentz-equivariant
source lift from unrestricted tracefree `H=65` into either `C_sigma`
repairs the current metric null-44 physical-socle failure. The same
logic applies to any polynomial degree and, by the original theorem,
even to other homogeneous grades in this unrestricted-source
category. This is **not** an unrestricted nonexistence theorem for
off-shell supergravity. It leaves transverse-only or on-shell input
maps, compensators, changed parents, nonlocal maps, and an equation
kernel or extension/gauge presentation open.

The next constructive choice must be stated in one of those different
categories. Repeating larger theta20 or theta22 source scans inside
the same unrestricted polynomial metric insertion class cannot
reverse the valuation obstruction.
