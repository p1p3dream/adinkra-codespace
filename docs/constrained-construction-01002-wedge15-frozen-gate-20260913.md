# Exact degree14 01002 -> degree15 01001 wedge multiplicities

Use the five original degree14 highest fixtures, without content changes.
Use all427 literal domain records and primitive coefficients from the certified
01001-from-01002 abstract coupling. The five copy receipts agree on this
normalization. PBW lists mean successive simple-root LOWERINGS in listed order,
as pinned by ExteriorModel::apply_action and state_for_word in the Rust source.

For each copy i reconstruct T_i=sum c_w e_alpha tensor F_word(h_i). Define
WEDGE as e_alpha tensor x -> x wedge e_alpha (RIGHT wedge). Degree14 is even,
so this equals e_alpha wedge x. The output must be a highest vector in
Lambda15 S of type01001, whose complete normalized target basis is sealed by
b1220beb0f9e93185dca091b4748090312518f813f27335e07750a8d731bf386.
This is an exterior symbol arrow, NOT the complete ordinary-source Q matrix.

Two associations are computed: first assemble all32 coupled spinor components
then gather their wedge; separately scatter each PBW contribution directly to
the wedge output. Equality is checked on all252162*5 coordinates. The exact
2 by5 multiplicity matrix is recovered with the sealed two-row minor336, then
verified against every coordinate. Its rank is certified by exact2 by2 minors
(or full zero/nonzero checks for lower rank), not numerical singular values.

Completeness: the target multiplicity is two, its two highest vectors were
fully certified independent, and all source-to-01001 Clebsch channels here are
multiplicity one. This yields the COMPLETE wedge image on the selected five
copies through this01001 channel. It does not include other adjacent irreps,
incoming arrows, momentum terms, constraints or gauge quotients.

There are661 shared PBW prefixes, depth at most15. Evaluate them depth-first;
no nullspace search, full irrep basis, or2^32 array is built. Cap each weight
space at1,000,000 coordinates. Five signed64 coefficient columns per live
prefix consume at most640MB over16 levels; all32 coupled components at most
1280MB; masks, final outputs and temporary arrays keep total below3GiB.
All coefficient arithmetic, maxima, guards, lowering, projection, rank and
residuals execute on GPU. Host reads literal artifacts and traverses word
metadata only.

Every lowering row has at most32 signed terms. Before forming it, require
32*max_seen<2^63. Before each coupled/direct-wedge accumulation, add
abs(c_w)*max_seen to an exact device-wide absolute bound and fail BEFORE an
unsafe product/sum. Before solving and full replay, bound both pivot products
and all determinant-scaled products, then use exact integer divisions/gcd.
These live guards may reject an inadequate i64 plan; they never permit wrap.

Literal controls: perturb a selected nonzero final wedge coefficient by+1,
recompute the target-span identity and require its residual nonzero; restore
before export. Independent raising replay checks every target raising row for
allfive output vectors. Four modes bind source/word/target seals and compare
all exported bytes. A positive or negative result concerns this one adjacent
channel only; neither rank nor a bounded commutant failure is irreducibility.
