# Exact joined vector and cubic lift on the frozen 61 rows

**A single vector+cubic correction fits the entire frozen 61-row panel.** The exact coefficient and augmented ranks are both 12. The pure-cubic obstruction remains valid in its own sector, but adjoining the certified vector image makes the source a member of the joined span. The conditional hook stage therefore was not started.

## Vector conventions and the old dual

Use the three exact vector-image basis directions already certified on the 39-row panel, in old factored-column order 1, 2, 3 (zero-based). Their global image width is three, so there is no missing vector direction. In the literal stripped reader their entries are the second Clifford construction, the principal `h` of seed zero, and `(trace-2h)/23` of seed zero, respectively. For the principal and trace reads insert active labels 16 and 18 with factors 1 and i and the exterior insertion signs. The first 42 vector values are inherited; only the 19 new rows of the same frozen panel require vector reads. The source and all cubic entries are inherited.

The normalized pure-cubic dual evaluates on these three vector directions to

```text
(0, -24442/23355, 48884/537165).
```

This is not the membership proof. The common joined solution uses only the second vector direction, with coefficient `-1445069/41062560` in this normalization; its dual contribution is precisely `8353/226800`. The cubic coefficients adjust jointly on all 61 rows.

## Membership and scope

The coefficient order is the 20 archived pure-cubic copy IDs, followed by the three vector directions. Direct exact substitution of the shared 23 coefficients gives 61 zero residuals. Twelve independent columns have determinant

```text
-1264328814151184444531682440394321279419069265872059802473988096 i
/ 2513463036141872406005859375
```

on zero-based panel positions `(0,4,12,18,19,23,31,41,45,46,59,60)`. Exact relations express every tested column in this basis. These positions are contiguous array indices, not the sparse row IDs in the earlier dual. The independent arithmetic audit verifies the minor, every column relation and source residual, and the three literal dual pairings without recomputing any physics row.

This result is limited to the fixed-a,v M-free first-momentum projection on the frozen panel, ending at manifest 21. No source after manifest 21, old top or source value, or hook direction was evaluated. Nothing is inferred about the remaining source rows.

[Exact receipt](p05_full32_metric_d9_vector_cubic_join-20261203.json) · [Arithmetic audit](p05_full32_metric_d9_vector_cubic_join-20261203-audit.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_d9_join_vector.py).
