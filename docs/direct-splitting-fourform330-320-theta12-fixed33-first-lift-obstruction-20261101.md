# Strict fourform330: fixed theta12 scalar symbol fails its first lift

## Result

The 33-term theta12-leading source with nonzero `L330` `j=1` scalar head cannot be extended through first momentum order under the strict projected `P320 D A4=0` constraint. This is a fixed-source obstruction, not a theorem excluding every theta12 scalar-positive symbol.

The source is the [certified zero-momentum witness](direct-splitting-fourform330-320-theta12-p0-scalar-witness-20261101.md). Its normalized scalar coordinate is 506,880. The complete theta14 correction family able to reach selected theta13 target grades `j=1,2,3` has **208** Spin(9)-invariant channels. On the **152** complex target coordinates in those grades, the exact real-form correction image has rank **145**. Adding the source's first-order momentum defect raises the rank to **146**. A 38-row rational target dual annihilates every correction column but evaluates on the defect as **54,174,874,575,360 / 794,771**, which is nonzero.

## Coverage and controls

The target highest bases at `j=1,2,3` and correction highest bases at `k=1,2,3,4` were reconstructed from exact Spin(9) raising systems. Large sectors were solved independently at two primes, rationally reconstructed, and checked against every original raising row. The target pivots detect all 152 invariant `W320` channels in the selected grades. The correction matrix includes both physical 84 branches and all 36 and 126 branches at each reachable grade. The 33-term source has support only at `k=1,2,3`, so its momentum defect can occur only at `j=1,2,3`; higher target rows are not needed for this negative test. The correction family on these rows is complete by radical-degree support.

An independent sectorwise replay contracts the stored dual against every one of the 208 correction columns and reproduces the nonzero defect response. Direct original-forward physical transport agrees with adjoint projections for four correction columns, including a `k=4/126` column with 2,989,408 source records. Three direct original-forward momentum columns independently agree with their adjoint projections. These holdouts do not substitute for the exact all-column dual replay, but they control the physical action and Hodge-pairing conventions.

## Boundary

The obstruction is for the displayed 33-term leading source. A different member of the theta12 scalar-positive zero-momentum kernel could have a different first-order defect and might lift. The next calculation should stream the **whole low-grade theta12 source space**, not another single witness: couple the certified 249-column `j=0..3` symbol matrix, the 119-channel `j=1` scalar row, all 119 relevant source momentum columns on `j=1..3`, and the complete 208-column theta14 correction image. A surviving necessary subspace then requires higher symbol and target grades. Any successful first lift still leaves higher momentum order, `C_sigma`, intrinsic `Fhat`, the physical quotient and off-shell closure.

Evidence: [exact correction-image and defect gate](../results/direct_splitting_fourform330_d1_20261031/theta12_witness_first_lift_j123_gate_v1.json) SHA `fa576563e46d92bfaa17051a71910d7e650f12102cbe51ea9ddc3e11ec602400`; [independent dual replay](../results/direct_splitting_fourform330_d1_20261031/theta12_witness_first_lift_independent_v1.json) SHA `acb3c62a3f3efaceba4302f9912a887088bfb8993fa32326d3743c2d12d5f523`.
