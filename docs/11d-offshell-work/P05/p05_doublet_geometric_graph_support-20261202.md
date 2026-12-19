# The independently gauged metric-connection spinor fails on pure form inputs

2 December 2026. The next fixed new-fermion source tested was the [archived geometric Rarita gauge graph](../../direct-splitting-p04-mixed-fermion-gauge-graph-20261031.md), not another copy of the vector-linear BF attachment. It has an independent gradient gauge and couples to the **whole** ordinary metric, including the metric scalar slots. Its untouched three-form inputs already exclude it. No augmented fit was attempted.

## Specify the source before testing the untouched inputs

The extra field consists of an independent gamma-traceless vector-spinor \(w\) and its spinor trace \(\chi\). The pinned trace decomposition identifies their direct sum with a vector-spinor \(W=\iota(w,\chi)\). Its own spinor parameter is independent of the old Rarita parameter, with \(\delta W=p\otimes\zeta\). This gives 88 raw and 80 pre-Euler odd quotient coordinates on signed \(+1\). No kinetic or eliminability claim is made for this graph.

The archived polynomial identity for its metric-source variation is
\[
 \iota a_i(p,h)=-f_i^{h}(p,h)
   +\tfrac12 p\otimes \big(\operatorname{tr}_\eta h\big)\epsilon_i .
\]
The second term is a gradient, and in the present signed weight the trace is identically zero. There is no independently prescribed three-form source in that graph. Thus the fixed extra variation on the ordinary bosonic section is \(a_i=-f_i^h\), where \(f_i=f_i^h+f_i^C\) is the old arrow.

On a metric pure gauge the new transformation is the new gradient applied to the spinor
\[
 \tfrac12\sum_{a\ne b}p_a\,\xi_b\,\Gamma_a\Gamma_b\epsilon_i .
\]
The checker confirms this lift on all \(8\times21=168\) coefficients of the six-axis quadratic momentum relation. Form gauges are annihilated by the metric-only map. These are exact gauge identities, not a dismissal of the graph as gauge-incompatible.

## Screen the missing inputs first, including common redefinitions

At pure time the old bosonic quotient has 12 metric and 32 three-form coordinates. All eight new arrows together have exactly the 32-dimensional pure three-form input space as their common kernel. The eight **old** arrows restricted to that space still generate all 80 old odd coordinates. Using that restricted concatenation, both exact split-prime tests give the simple-type Hom upper bounds \((6,0)\). Thus a shared Clifford embedding can have injective rank at most \(48<80\) on the generated subspace. This fails before considering any of the graph's new coordinates or a full augmented section.

There is a potentially misleading change of coordinates: a constant shear through the old quotient sends \(a_i\mapsto a_i+f_i=f_i^C\). In that presentation the common zero space is the 12-dimensional metric space. The old arrows on those inputs generate 64 and the simple bounds \((28,24)\) do not decide that restricted test. This is **not a pass** for the graph. The same shear can be undone, and the pure three-form variations in the flux presentation are only a common copy of the old outputs. Their generated graph has the same shared-map obstruction. Both descriptions have exactly the same joint augmented row relations.

This strengthens the [metric-vector-only support exclusion](six-new-fermion-support-20261202.md): with the ordinary gauge quotient and projected old arrows fixed, **any** extra sector silent on all pure three-form inputs, or a common old-output graph there, is excluded regardless of its metric couplings, number of fields or kinetic. The next independently specified candidate must provide a genuinely new variation on pure form inputs, not merely move the visible support by an old-output shear. This does not prove sufficiency of arbitrary form support or constrain a changed old gauge quotient.

[Receipt](p05_doublet_geometric_graph_support-20261202.json): 0036de774bd81e363694dedc7fdea2bd5d437181e39e958adf13f392c15f7b68. Two runs matched byte-for-byte. Replay:

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_geometric_graph_support.py
