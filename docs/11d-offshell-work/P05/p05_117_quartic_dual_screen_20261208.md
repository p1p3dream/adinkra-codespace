# Quartic obstruction: one possible scalar on the factorized Maxwell branch

This computes the obstruction *space*, not the literal obstruction class. The ordinary four-form Cartan extension is only established through order two.

At total momentum order four the obstruction lies in Tor_(12,16) of the 11D Cartan ring B. Multiplication in the original Koszul homology gives a Spin(11)-equivariant perfect pairing of that group with Tor_(4,6) into the one-dimensional Tor_(16,22). Indeed augmentation by the archived regular sequence onto the Artinian graph is a multiplicative quasi-isomorphism for the zero-momentum Koszul complexes. On the reduced complex perfect multiplication to coefficient degree six and exterior duality in dimension sixteen give a perfect pairing on cohomology, as the two differentials are graded adjoints. This proves that the ORIGINAL product pairing is perfect; it does not claim that the graph is Spin-invariant. The original top line carries the trivial character of the connected semisimple Spin group. Thus the dual groups have identical Spin(11) multiplicities (B5 irreducibles are self-dual).

For the widest possible equivariant quartic defect, decompose Sym^4(11) tensor Lambda^4(11). The smaller budget applies when each correction is chosen, if it exists, by equivariant linear splitting on the diagonal tensor span of p to the appropriate power times i_p v. At order four this defect factors through p^3 tensor i_p v and hence through input vectors lying in ker c on Sym^3(11) tensor Lambda^3(11), with c the joint symmetric/exterior contraction. The alternating character Sym^3 tensor Lambda^3 minus Sym^2 tensor Lambda^2 plus V tensor V minus 1 is exact by the contraction homotopy in the third-jet type budget. This is an upper bound for the diagonal span and does not restrict arbitrary choices on other branches.

For every type in the wide input use the exact Weyl multiplicities of the degree-six dual Koszul terms and run the signed highest-coefficient deletion calculation in characteristic zero, using rational arithmetic for the constraint and deletion ranks. The table records actual dimensions, not estimates from sampled momenta.

| Type | Wide multiplicity | Smaller budget | Dual cochains (5,1) -> (4,2) -> (3,3) | Ranks | Tor multiplicity |
|---|---:|---:|---|---|---:|
| 1430 | 1 | 1 | 4,7,3 | 4,3 | 0 |
| 26520 | 1 | 1 | 0,0,0 | 0,0 | 0 |
| 330 | 2 | 1 | 3,5,2 | 2,2 | 1 |
| 15400 | 2 | 1 | 2,3,2 | 1,2 | 0 |
| 181545 | 1 | 0 | 0,0,0 | 0,0 | 0 |
| 4290 | 1 | 0 | 6,10,5 | 5,4 | 1 |
| 85085 | 1 | 0 | 0,0,0 | 0,0 | 0 |

The two inputs have dimensions 330330 and 43680. For the factorized branch only the 330 admits any quartic obstruction, with just one scalar to test. For the wider input there are at most three scalar coordinates (two 330 and one 4290). A nonzero Tor space is not an obstruction until the actual residual is read there, with all earlier allowed freedoms handled. No cubic solution, quartic pass, quartic failure, or selected-copy conclusion is inferred.

Replay: python3 p05_117_quartic_dual_screen_20261208.py from this directory, using the adjacent first- and second-jet highest-coefficient conventions.
