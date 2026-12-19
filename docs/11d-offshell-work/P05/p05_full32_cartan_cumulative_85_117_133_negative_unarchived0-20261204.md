# Site 0 has new literal pair prefixes and a final cubic cursor

The first unarchived coordinate is site **0** (radical degree **2**). Its saved outer supports, in mode order **−1, 0, +1**, are **(0,24,83)**. The zero minus mode eliminates one ordered pair term. Among the two unread sites with zero minus mode, site 0 has the smaller plus support and the smaller zero support. This is a selection heuristic, not a bound on cubic work.

The saved outer pricing was **9,947** work units; it was not replayed. Materializing only the selected nonzero covectors for use cost **9,813**. Constructing the actual six ordered pair terms at site 0 cost **627,954** and yielded prefix supports **(89,678,1362)** in total modes **0,1,2**. The checkpoint contains the six terms, sums, and native term order. No pair from another site was used.

The initial process hit a variable-shadowing error at the first pair checkpoint write, before any stencil was durable. The corrected sequential recovery charged **1,324,577** work units for that abandoned prefix against the same 15M cap. The meter stopped at **14,999,998** total; the next increment costs **3**. The five earlier cubic factors are complete. Resume **triple:2;1** at zero-based index **897** of **1,362**, inclusive, key **(2,37,64679)**, coefficient **−14**, with the **6,008-entry** exact accumulator. The combined cubic/quadratic/linear stencil and literal field contractions have not been completed.

No new row was committed. The audit verifies exact ranks **13/13**, one common substitution and all **112** kernel directions on the unchanged thirteen rows, all **125** IDs and both tails. No earlier site was replayed.

[Checkpoint](p05_full32_cartan_cumulative_85_117_133_negative_unarchived0-20261204.json) · [Audit](p05_full32_cartan_cumulative_85_117_133_negative_unarchived0_audit-20261204.json) · [Local pair prefixes](p05_full32_cartan_cumulative_85_117_133_negative_unarchived0-20261204-site0-pairs.json.gz) · [Native partial](p05_full32_cartan_cumulative_85_117_133_negative_unarchived0-20261204-partial.json.gz)
