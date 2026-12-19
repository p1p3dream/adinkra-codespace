# Count-three Cartan parameter sectors: 36 and 432

These are the two specified sectors of \(H^2(B_k)/P\) left open by the [previous null solution reduction](p05_full32_cartan_null_solution_surplus-20261203.md). The ordinary polynomial-resolution premise and the specialized long exact sequence are unchanged. No atlas, bracket, or thirty-sector replay is used.

## Count-three 36: the actual parameter exhausts the cohomology

The [sealed Bockstein source](p05_full32_cartan_missing_36_first_bockstein-20261203.json) already supplies genuine compact dimensions \(24\to54\to45\) and nonzero incoming and outgoing minors for ranks \(21\) and \(32\). The fixed leading parameter \(T_0\) is not a boundary: its specified first Bockstein is the sealed nonboundary \(\tau\). Hence the two lower rank bounds sum to \(53\) and are sharp by square-zero and this known class.

Reconstruct only the archived 54-column degree-two evaluation basis. Its saved quotient representative is closed and matches its recorded digest. The Bockstein solve multiplies that representative by \(-1381083169695989760\); applying the saved scalar reconstructs the **actual** 3,082-entry \(T_0\) at digest
\( \texttt{f977cf18fecdcdfc2f7428da254fa91abafd5db0011a411002dece3c43631d93}\).
It is closed in the reconstructed basis. Thus \(H^2\) is one copy of the \(36\), it is precisely the \(P\)-copy, and this sector contributes zero surplus. The old incoming and outgoing matrices are not recomputed.

## Count-three 432

The independently counted compact cochains have dimensions \(50\to137\to163\), with no \(P\)-column in this count/type. Exact stabilizer equations reconstruct the ghost-one bidegrees \((33,17)\) and ghost-two bidegrees \((66,60,11)\). Their exact evaluated differentials square to zero on both source bases. The two selected minors modulo \(65521\) are \(5768\) (rank lower bound \(44\)) and \(47086\) (rank lower bound \(93\)). They sum to \(137\), so the square-zero bound gives exact ranks \(44,93\) and \(H^2=0\) in this sector. There is no modular-deficit inference.

Thus the two requested count-three sectors contribute no surplus. The separate [whole-complex Artinian calculation](p05_full32_cartan_artinian_null_exhaustion-20261203.md) supplies the global bound; this compact receipt does not by itself exhaust the other counts and types.

[Exact receipt](p05_full32_cartan_count_three_surplus-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_count_three_surplus.py).
