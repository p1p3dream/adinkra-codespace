# Exact higher D5 and D7 source composition

Scope: old selected columns e7 through e12. This runs exterior/source arithmetic only and compares existing pre-Ward word operands. It never opens the physical seed, runs Ward, folds a noncompact action on a physical cochain, or evaluates a pole. The compact 84 table is pinned archived input, not independently reconstructed here.

Use the exact charge-pair map in ../pair120 over Q(c), c²=-1, and the archived diagonal native vector metric (1,1,-1,1,-1,1,-1,1,-1,4). F1 contracts the common leg then wedges; F2 takes the signed, metric-normalized Hodge dual of the wedge. For a 4-form intermediate the inner stage takes the metric adjoint, with μ(d)/(μ(a)μ(b)). For a 3-form intermediate it uses the archived F_i(a,d)/μ(a) direction. Wedge the charge-pair outputs in the stated order. These are fixed maps with good-prime denominators; none of the six higher constructions calls a new modular highest-weight solve or line choice.

| Column | Exterior route | Old physical parent | Overall archived coefficient before identity/square split |
|---|---|---|---|
| e7 | 120-22 | old120 | -1/(112c), minus center |
| e8 | 120-11 | old120 | -1/(112c), minus center |
| e9 | 210-11 | old210 | 1/(64c), plus center |
| e10 | 210-22 | old210 | 1/(64c), plus center |
| e11 | 210-222 | old120 | 1/112, minus center |
| e12 | 120-222 | old210 | -1/64, plus center |

The coefficients are taken from bound retained x13-read.py, not refitted. In particular e12 uses the 120 outer Hodge route and old210 physical parent, unlike e11. Three Hodge steps are odd, so neither degree-seven normalization includes the degree-five anti-trace factor 1/c. This source certificate is not a new regularity-at-the-cone proof.

certificate.json compares all four exact D5 tensors termwise after specialization and all six pre-Ward banks, including implied zeros. Word comparison uses archived sorted raw charge operands and the pinned compact 84 table, preserves the open charge label and lead flag, and verifies e11 on actual retained tuple (1,108,24,65439) and e12 on (1,116,46,32703). The four D5 bank checks use that latter retained tuple as well. For D7 the bank SHA is taken from the corresponding archive receipt, rather than inferred from a scalar.

Separate PBW controls with pinned abstract oldmap residues reproduce e11=49134 and e12=48534 at word coordinates (65,3355,13). These are source entries, not pole scalars. Folded precursor term counts follow the merge of identical exterior words, and are not raw path counts in source-auth13.json. The physical pre-Ward banks do not use either abstract oldmap: price7.py and price13.py use fixed output_repr from the old physical parent families and the compact input table. A separate exact lift of abstract oldmap-210 strengthens its PBW control, not a missing physical coefficient here.

Replay: extract the evidence bundle in fresh scratch, verify SHA256SUMS, then run cargo run --offline --locked --release > replay.json and compare against certificate.json. Archived historical source files are inert references.
