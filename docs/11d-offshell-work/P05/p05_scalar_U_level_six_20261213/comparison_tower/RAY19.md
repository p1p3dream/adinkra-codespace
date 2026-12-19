# First Clifford images at the maximal height

Assume [VOLUME19](VOLUME19.md), with its letter conventions and
maximum height 19. The following filters apply without a numerical
cutoff or an imposed grading. They do **not** assert that any listed
profile extends to a free deletion.

## Single and mixed profiles

Let m,h be the two bit sets of nonzero first channels, on the Z and
B summands of the top respectively. Zero means that the summand is
absent. Bit zero comes first:

    Z = 3111:  2000 2200 2220 2222 4000 4200 4220 4222
    B = 3333:  2222 4222 4422 4442 4444

The charges here are the 16 lowering letters. The first maps are
actual maps, not the dimensions available one height down.
[Exact table](ten_v19exact.log), lines beginning "masks":

    top               masks                        min dim L   min D
    Z                 20                                  128    486267
    Z, other          182,240,242,244,246                1319   2021824
    B                 22,28,30                           6468   8602034
    both, no 2222     18 pairs (Cartesian product)        6596   9088301
    both, with 2222   33 pairs (cheapest 190,7)          4217   6764464

The prices are lower bounds for the generic multiplicity dimension
D by the same two-layer argument as VOLUME19. Charge a shared type
only once, even if two copies may be needed. In particular there is
a gap above the 44+84 first image: adding just a 36 is impossible.
Nothing here establishes that a deletion even in the first row exists.

## The linear test

Use the active null ray of [LONGITUDINAL44](LONGITUDINAL44.md).
Over the Laurent field adjoining a square root, the active Clifford
algebra acts on F tensor U, F its 256-dimensional simple, with
arbitrary spectator action on U. On the top the ray actions are
literally the first maps, with a common nonzero normalization.
Project the top input into F in **every** multiplicity coordinate.
For the resulting pair of unrestricted linear maps z:Z -> F and
b:B -> F, require

    (a,t) -> Gamma(a) z(t),    (a,u) -> Gamma(a) b(u)

to vanish on each missing irreducible summand. Also impose the
linked 2222 relation of VOLUME19. Both coefficients of that relation
are nonzero, so choose one common rescaling of the entire b variable
to make the sum of our two lowest readings zero. When just one
summand is present this channel must vanish. The 2000 channel on Z
always vanishes.

The kernel of these equations is Spin(9)-stable. A claimed channel
must have nonzero evaluation somewhere on this kernel, not just
belong to the allowed mask. Conversely, taking all kernel coordinates
in the evaluation map into F tensor (kernel dual) realizes every
such nonzero reading **for this linear test only**. This allows
arbitrary spectator multiplicities and does not impose an extension
to other momenta, the other charges, or the incoming resolution.
For mask 20 the unique kernel line is the inclusion of Z into F:
the odd action from Z has target 44+84 and both parts occur, since
the action of any unit label is invertible.

## Exact certificate

[ten_v19exact.rs](ten_v19exact.rs) uses the following models.

* On S the four creators, four contractions and parity are g_i,
  with inverse metric 2 on complementary null axes and 1 on the
  last. The spin pairing uses complementary masks with sign
  (-1)^popcount(t AND 10). On F use eight creators scaled by 2
  (labels 8 to 15) and paired contractions with that spin sign.
  The vacuum has doubled weight (0,0,0,-4).
* Write the top types as gamma-traceless spinor-valued k-forms
  for k=1,4. Extend maps by zero on the gamma wedge from degree
  k-1, using the inverse metric. This models the quotient by the
  wedge image: the lower types occur once and wedge injects there
  (the eigenvalues (k-r)(10-k-r) for r<k are nonzero, as in
  [SPECTRAL14](SPECTRAL14.md)).
* For every dominant weight of Hom(raw k-form spinors,F), require
  the gamma equations and highest-vector equations. The simple
  actions on S are g_i g_(5+i) for i=0,1,2 and g_3 g_8.
  On the vector use their commutators with g and extend to forms.
  Four times the lift to F is sum Gamma(R t) Gamma(t-dual).
  The reader checks its commutator against every Clifford label
  on all 256 basis states with the factor four. The integral
  elimination uses a modular pivot search at 1000003. Each free
  column is reconstructed with a nonzero diagonal entry and checked
  on **every original integer equation**. The modular rank is a
  lower bound; the independent lifts make it exact. The weighted
  sums of highest multiplicities are checked against 256 times
  128 and 256 times 672.
* Only the lowest input in each forbidden channel is needed. For
  a highest map the value on any raising word applied to that input
  is the same raising word on its value. Write I_j for the wedge
  of the first j negative axes. Embed a blade A in the spinor pair
  as sum g_A(t) tensor t-dual. For B take the form I_4 and blade I_j
  for j=0..4. For each Z hook use the first negative axis and blade
  I_j for j=1..4. These are lowest vectors by construction, still
  nonzero after top projection: the t=15 term has the extremal
  second spinor t-dual at mask 0. For Z forms use the alternating
  split of I_j into one axis and the remaining j-1 blade. This too
  survives projection: the discarded S tensor S copy of G_j under
  gamma wedge has nonzero blade j+1 component (take a vector axis
  outside the j indices, multiplying the j-blade on the right).
  Thus it cannot contain this pure j-1 component.
* On these small exact highest spaces the program uses checked
  integer elimination, with gcd reduction, first on all misses
  and the link and then with each claimed channel appended. It
  prints a profile only if every claimed channel increases rank at
  some weight. It tests every even m below 256 and h below 32 with
  matching 2222 flags. No general nonlinear inference from a finite
  field solution is used.

## Independent checks

[Highest reader](ten_v19highest.rs) and [log](ten_v19highest.log)
at 1009 give the same pure kernel dimensions, asserted by the
exact reader. For Z the [all-weight reader](ten_v19cl.rs) and
[log](ten_v19cl.log) at 65521 use the opposite polarization and
no raising equations. They test all basis constraints in every
dominant weight space, including non-highest vectors. The Z hooks
are obtained in V tensor exterior^j V by subtracting the wedge
and contraction components, with denominators j+1 and 10-j.
Antisymmetrized gamma blades include the metric correction when
a null pair occurs. The reader checks the full Clifford
anticommutators. Orbit-weighted nullities agree with the exact
dimensions for all 64 pure Z allowed sets, including the unique
trivial line for 20. These are checks of the linear symbol and not
tests of the physical kernel. For the latter see [WAVE3](WAVE3.md).
