# A large obligatory wall in the top-generated spectator cases

Use [RAY19](RAY19.md) and its notation. Write the active Clifford
span of the height-19 top T at a nonzero null momentum as F tensor
K0, F the 256. It lies in the radical volume by [NULL-VOLUME](NULL-VOLUME.md).
Use **only K0**, not the whole of K in that note. The following
bounds have no size cutoff:

    spectator in K0      cost in D at least
    7111                    18,929,248
    7333                   132,941,268
    both                   151,870,516

These are package costs, not ranks of selected columns. In
particular pure Z mask 240 requires 7111: it is the sole possible
type in the first-map kernel by [the highest test](ten_v19highest.log)
and the exact dimension 1920. For other masks a possible
constituent of a linear kernel need not actually occur. The result
does not apply to pure Z mask 20, where K0 is trivial as a Spin(9)
representation and [NULL-TRANSLATIONS](NULL-TRANSLATIONS.md)
gives D >= 488332. Even the sum of the two costs here is below the
ambient ceiling 5146 times 65536. No exclusion by that ceiling is
claimed.

## Reaching a volume with no higher-order corrections

Take the null ray on the first axis and measure a second doubled
height on one transverse axis. The sum of heights on M=C/mC is
at most 22. Indeed the cubic generator heights sum to at most 6.
Of the 32 labels, eight have signs ++, eight have signs -- and
sixteen have mixed signs. At zero all anticommute, giving at most
16 more. The sum-22 face therefore comes from the (3,3) generators
by all eight ++ letters followed by mixed letters. The group
preserving this decomposition has semisimple part SL(2) times
Spin(7); the mixed labels are the doublet times the spinor eight.
At (3,3) the generators are 8 and 112, the trace and traceless
parts of Sym^3(8) respectively, both SL(2)-trivial. Each occurs
at most once.

Suppose K0 contains one of the stated spectators. Project T into
F tensor this copy in a Spin(9)-equivariant decomposition. This
map is not zero, since T generates the span under the matrix
algebra. Thus the dual spectator embeds into Hom(T,F). At
transverse height 7 this Hom space is Hom(T at -3,F at 4);
equivalently use its opposite weight. In the tensor picture a
nonzero component to spectator height 7 reads T at 3 and has
F height -4. Here F at -4 is one-dimensional and trivial on
Spin(7). The spectator slice is 8 for 7111, 112 for 7333.
Consequently the reading is on the matching Z or B part of T
respectively. This conclusion would not follow from a dimension
count of the spectator alone.

Apply all eight active labels positive on the second axis. They
are a maximal isotropic set acting by eight creations from the
vacuum F at -4 to F at 4; their product is nonzero there by the
Clifford relations. By [VOLUME19](VOLUME19.md) the T input is the
image of a (3,3) generator by the sixteen first-positive letters.
The eight new letters take (19,3) to (11,11) in their constant
term. Positive ray orders add two per order to the first coordinate,
so **every** correction is above sum 22. The nonvanishing therefore
holds on the vertex itself. It reads exactly the eight ++ and
all sixteen mixed letters.

The full mixed product on the ++ images now injects the entire
8 or 112, by Spin(7) irreducibility and invariance of the volume.
If both occur their images are disjoint. On the face the free
exterior module on those generators maps injectively: a nonzero
kernel would meet its top-word socle. This proves lower bounds
of 8 or 112 times 65536 on the **face of M**, not directly on D.

## Transport and package prices

Use instead a non-null momentum perpendicular to both axes. The
mixed letters preserve the sum-22 face and generate a nondegenerate
Clifford algebra on 16 generators there: their bracket pairs
the two spinor eights through Clifford multiplication by the
non-null transverse vector. Lift the ++ generator subspaces
equivariantly over this trait for SL(2) times Spin(6). All mixed
PBW words continue to inject by the unit minor at zero. Thus this
block is regular for the mixed Clifford algebra at the generic
point, with the indicated generators. This lift is essential:
we do not cancel a simple in a subcharacter inequality.

The full 65536 simple has top sum 8. In the polarization by a
half-spinor of Spin(10), fill all four ++ modes, no -- modes and
choose freely among the eight neutral modes. This gives shift
(4,4,0,0,0) and the neutral Clifford simple F0 of dimension 256.
Hence the sum-22 face is F0 times the sum-14 face of X with this
shift. Strip F0 by matrix units. By the lifted free block, the
sum-14 face of X must contain the selected generators times F0*
with shift (4,4,0,0,0) added to their original (3,3,...) weights.
For example for 7111 this is **2048** obligatory dimensions of
that face, not 524288.

On a highest sum the Levi highest multiplicities are the full
Spin(10) highest multiplicities with that sum: all non-Levi
negative roots strictly decrease it. The [reader](ten_volume_wall.rs)
multiplies the generators by the exterior character of the dual
neutral modes and folds by the positive roots of A1 and D3.
It checks the neutral simple times its dual against the full
neutral exterior character, then charges the indicated D5
representations in full, with both signs when distinct.
[Results by key](ten_volume_wall.log). As a control the sum of the
two profiles agrees at every wall key with the incoming inventory,
including all multiplicities. Other heights and the actual wave
test remain separate conditions.
