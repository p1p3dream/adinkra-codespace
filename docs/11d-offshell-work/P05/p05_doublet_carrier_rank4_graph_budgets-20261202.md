# P05: Total-rank-four graph and inertia budgets for fixed \(c=0\)

Total \(H_{33}\) rank four has three distinct cases, according to its visible principal rank \(r=2,3,4\). For the original protected \(16\)-square the rank is \(14-3r+2s+t\), where \(s\) is its original graph mismatch rank and \(t=\operatorname{rank}(C|_{\ker L})\). Thus \(2s+t\le3r-5\), and \(s\le2\) for this original square because there are two graph rows. With visible signature \((p,n)\) and restricted core indices \((a,b)\), the original square inertia is \((9-3p+s+a,5-3n+s+b)\). These are not the previous rank-three augmented budgets.

A nonpositive visible \(H_{33}\) is impossible regardless of its invisible block: its protected principal detector still has at least nine positive directions, and the unchanged negative exterior diagonal gives a tenth rank direction.

## Visible rank two: off-image mixed columns are mandatory and constrained

The escape into the visible cokernel must have rank one. Supported mixed columns already fail the earlier visible-rank-two obstruction, which does not use the invisible bottom. The original squares force \(s=0,t\le1\), so the visible plane lies in \(TN\). Their rank is eight or nine, leaving no room for any cross escape at the **tensor** level.

Write the mixed block on an active invisible pair as a supported part plus \(a w\), where \(a\) is a visible representative outside the plane and \(w\ne0\) is the pair's row. The original graph-subtracted extra two rows vanish for the baseline and for the supported part of the chiral-free cross probes. The residual from \(a w\) on those rows is \(\sum_j Q_j a\,(wC_j)\). The three rows \(wC_j\) are independent for every nonzero \(w\): their even and odd parity groups each use the same invertible three-square. Consequently **\(Q_j a=0\) for all three channels on every active side**. If both invisible pairs are active, the off-image direction also lies in \(TN\). The full invisible Schur restriction after the one off-image escape has rank zero. None of these facts assert that the mixed rectangle can pass.

## Visible rank three: supported mixed columns with a rank-one invisible remainder

The mixed block is supported, but the rank-one Schur remainder \(R\) in the invisible principal block changes the six-probe bottom. On each invisible pair that sees \(R\), its extra contribution is \(D=-I_3\otimes R_{\rm pair}/2\), of rank three and of the opposite sign to \(R\). Embed \(D\) with zero entries in the original two graph rows. If the pair is inactive, take \(D=0\).

Split the enlarged tail into the nondegenerate part of \(D\) and its kernel. Eliminate the nondegenerate part, producing the corrected core \(C'\), and let \(s'\) be the mismatch rank into \(\ker D\), with restricted corrected-core rank \(t'\). The exact enlarged-square rank and sign budgets are
\[
 14-3r+d+2s'+t'\le9,\qquad
 (9-3p+p_D+s'+a',\ 5-3n+n_D+s'+b'),
\]
where \(d=\operatorname{rank}D\). For an active pair at \(r=3\), \(d=3\) gives \(s'=0,t'\le1\). The original graph rows lie in \(\ker D\), so **every active side has zero original mismatch**. At least one side is active, and if both are active the visible plane again lies in \(TN\). The old rank-three proof cannot be applied as though \(D=0\).

There is also a sign exclusion: visible signature \((1+,2-)\) with negative \(R\) is impossible. On its active side \(p_D=3,n_D=0\), so the negative count of the enlarged square is \(-1+b'\). Nonnegativity forces \(b'=1\), making the square rank nine with no negative direction. The full tensor has a fixed negative exterior diagonal, contradicting the cap.

## Visible rank four: supported mixed columns and zero remainder

The original budget is \(2s+t\le7\). The enlarged square has \(d=0\), hence \(2\hat s+\hat t\le7\); in particular it allows augmented graph ranks up to **three**, not two. At augmented rank three its restricted core has rank at most one. For either square the applicable inertia formula still uses the actual shared visible indices \((p,n)\), now summing to four.

These are necessary exact conditions only. The new rank-four branches have not been fitted.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_graph_budgets.py) · [Receipt and literal parity patterns](p05_doublet_carrier_rank4_graph_budgets-20261202.json).
