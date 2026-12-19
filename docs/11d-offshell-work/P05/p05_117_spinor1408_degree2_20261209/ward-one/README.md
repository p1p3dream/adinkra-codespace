# One mixed-stabilizer derivative on the native zero-creator vacuum

At δ=1 let A(w)=P0(w⊗seed), with w the compact input and no charge-creator label. For a=0…8, let J=J_(e_a,n) be the positive forward action with vector sign v↦(e_a·v)n−(n·v)e_a and spin sign [Γ(n),Γ(e_a)]/4. The backward row for J A at target (r,t,u,w) is the sum of:

1. Same grade r: the archived positive right spin row actions[a].right, leaving w fixed. Each [j,dual(i),x] means x times the preimage step of Q_j followed by that of Q_dual(i). The factor −metric(i)/4 is already in x, from the right Clifford metric. In the vacuum chart the radical primitive is −c g_left on t and the active primitive is (−1)^popcount(t) g_right on u, with c=41224.
2. Source rr=r+1: comp[a][0], positive as stored, applied to the same target chart indices with theta evaluated at **source rr**.
3. Source rr=r−1: comp[a][1], positive as stored, again using source rr.

Skip source rr outside 0…4. For compact compensator i<36, theta is the archived input-w row actions[9+i].w **minus** the vacuum right row actions[9+i].right. Compensator labels 36 and 37 instead multiply by 4−rr and rr. There is no open j-label action in either the native term or theta. No further factorial, center phase from a creator, factor of two, or minus sign is required.

The lambda path is the inverse action on the argument, so its linear term is −Jλ. The two compensators were solved for precisely those two signed tangent parts. Conjugating the first part by the radical scaling gives s^−1 and the second gives s^+1. In a source-radical degree rr column, interpolation therefore selects target degrees rr−1 and rr+1, respectively. This proves the two inverse source-grade rules, including why the Euler labels are evaluated at source grade. Using a negative native root would negate the entire Ward row, not only the right-spin term. The archived generator-to-geometry binding is the same as in [center-mark](../center-mark.md).

The central operator commutes with J in the full covariant Fock-zero family. In particular it can be applied before or after this derivative on an actual A(w), with center migration of the moved chart grade and its target vacuum normalization. This relies on covariance for the compensated lambda-center implementation and is not asserted for arbitrary malformed chart arrays.

## Independent source-only check

The [Rust checker](src/main.rs) reconstructs the marked exact Clifford root and tangent matrices from the immutable Clifford device, tests all 18 signed tangent pullbacks against the recorded compensator rows, and tests 360 coefficient extractions by first-order radical-scale interpolation. It separately compares positive right-spin coefficient tables and verifies pure chart spin commutation with the finite center over all 9×256² right chart rows, plus the nine exact pure-label commutators. It does not read a seed or assert a physical coordinate.

From this directory invoke cargo run --offline --locked --release with the archived ward-local/inputs/tables.json and SQPGATE1 device.json.bin as the two arguments. The executable pins their full hashes at startup. See [run log](check.log).
