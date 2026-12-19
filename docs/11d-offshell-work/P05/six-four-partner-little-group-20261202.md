# Four potentials cannot give a faithful local readout of the four gravitino partners

The [literal partner extraction](p05_doublet_four_partner_locality-20261202.md) gives two independent tensor curls (rank six altogether) and four independent vector curls (rank twelve altogether). Both Cartan copies are in signed weight +1. The implementation's one-source-tensor bound excludes the 3-vector/1-two-form character floor even for an onto readout with a kernel. Here is a complementary result for **any** split when the readout must identify the source waves faithfully with these old waves. The source Euler equations may couple its fields.

## A gauge quotient test at a single null momentum

Take a null coframe p,n,e1,e2,e3 with p·n=1 and spatial screen S spanned by the e's. Ordinary vector gradient gauge gives V/<p>. Ordinary two-form gauge gives Λ²(V/<p>). In the Lorentz little group of p the three infinitesimal null rotations take n to e_i and e_j to −δ_ij p while fixing p. Modulo gauge their common fixed spaces are:

* vectors: S, dimension three;
* two-forms: Λ² S, dimension three. In fact the n∧u component changes by e_i∧u; this cannot vanish for all three i unless u=0.

All four old wave families A+, iH+ + T+, A−, −iH− + T− have this fixed-screen property modulo their ordinary gauges. Let L be a Lorentz-equivariant local potential readout from source solutions modulo the independent ordinary gauges onto that target. If L is injective there, L(N_i w)=N_i L(w)=0 implies N_i w=0 for every source wave w. This uses invariance of the source wave space and injectivity on gauge classes, not independence of its equations, a positivity assumption, or a prescribed Maxwell kinetic. The common fixed space of a direct sum is the direct sum of the fixed spaces; arbitrary correlations between source fields cannot relax this condition.

A regular 5D Lorentz-covariant potential symbol with no external spurion can map a vector a to a two-form only through p∧a, with zero curl. In the reverse direction a two-form B can contribute to a vector only through contraction with p (up to scalar functions); this gives zero vector curl on its fixed-screen polarizations, independently of the representative. A Hodge dual on the three-dimensional screen alone is not such a spacetime potential map. Consequently each source vector can supply at most three old vector-curl directions and each source two-form at most three old tensor-curl directions.

With N_v ordinary gauge vectors and N_t ordinary gauge two-forms, a faithful readout must satisfy **N_v ≥ 4 and N_t ≥ 2**. No split with N_v+N_t=4 works. Six potential flavors are a lower bound under these hypotheses, *not* six independently propagating triplets or a parent action. A larger system can have differential constraints correlating its vector and tensor waves while leaving only four physical triplets. Changed gauge identifications, additional Lorentz types with nonzero readouts, a noninjective readout with hidden source waves, or a nonlocal/spurion-dependent readout require separate tests. The earlier one-tensor bound does not require this injectivity.

[Exact little-group check](six-four-partner-little-group-20261202.json) and [checker](../../../scripts/offshell11/p05_six_four_partner_little_group.py). This concerns the untilted pair; the [finite-tilt target](six-completed-form-projection-20261202.md) and [full-sector fixed-arrow obstruction](six-full-signed-clifford-embedding-20261202.md) are separate.

**Independent review:** Proof and source inspection upheld the lower bound for a wave readout that is both onto and injective modulo the stated gauges; the reviewer did not replay the checker. If the readout is only onto, a nonzero null rotation of a source wave can lie in its kernel. For example, a two-form class n∧u at null p can give a nonzero vector curl via contraction with p. This illustrates where the fixed-screen proof fails; it is not a counterexample satisfying all the faithful-readout hypotheses, or a construction of a regular gauge map away from the null cone. The separate one-source-tensor obstruction still applies in its own scope. The local checker was replayed byte for byte.

The bound is [attained for the untilted bosonic equations](six-partner-spectrum-20261202.md), without claiming an action or off-shell closure.
