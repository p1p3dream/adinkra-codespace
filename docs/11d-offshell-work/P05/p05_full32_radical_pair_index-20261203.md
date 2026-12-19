# A two-projector index formula for oblique radical links of arbitrary finite length

The [elementary oblique calculation](p05_full32_oblique_elementary_link-20261203.md) rules out preserving the two-word ranks at a single colength-one link. There is a direct formula for the entire rank change, valid without a flag, an exterior basis or a choice of a missing line. In particular combining several elementary links cannot hide an **odd total reduced colength** on a real or suitably reflection-matched finite interface.

Work after active-factor extraction on the unramified trait. Take two anticommuting operators with equal square delta (or both minus delta). Their product W has square -delta squared. Over the complex fraction field I=W/delta has spectral projectors p+ and p- onto eigenvalues +i and -i. For either stable lattice X form the fractional lattice

    H(X) = X + I X = p+ X ⊕ p- X.

Both inclusions X ⊂ H(X) ⊂ delta^(-1) X are integral lattice inclusions in the generic space. Multiplication by delta identifies H(X)/X with (delta X + W X)/delta X, which is exactly the image of W on the honest special fibre X/delta X. Write r_X for its rank. It equals the length of H(X)/X.

For a stable inclusion L ⊂ V let k=length(V/L) and let a+,a- be the lengths of p±V/p±L in their respective generic eigenspaces. Adding lengths along the two chains from L to H(V) gives

    r_L - r_V = k - a+ - a-.

Each projected quotient is an image of V/L, so its length lies between zero and k. Real conjugation interchanges the projectors for real lattices. In the complex case a lattice-preserving compact symmetry fixing the first radical label and reversing the second also interchanges them. In either case a+=a-, so the rank change is k modulo two. The [archived reflection](p05_full32_oblique_elementary_link-20261203.md) supplies one such pair for a Spin(9)-compatible complex link. Without this interchange the conclusion can fail: a complex eigenline modification can have projected indices 0 and 1 and zero change in both null ranks.

For k=1 this reproduces the exact change +1 or -1. For arbitrary commensurable lattices one can subtract the formulas relative to their stable intersection, using signed indices. For a finite string of generically invertible regular links the ranks telescope along the string, while the colengths add upon identifying the generic fibres. To use the parity conclusion the same two labels and exchanging symmetry (or real form) must be carried through the links. In the two-ended shift architecture the forward Fredholm index on the closed word image is the left endpoint rank minus the right endpoint rank; the intervening finite site terms cancel. The paired backward index has the opposite sign for the matched endpoints. Thus even a multi-link interface of odd total reduced colength fails this particular [opposite symmetrizer test](p05_full32_bilateral_word_index-20261203.md). An even length is not sufficient for symmetry, nor would an even-length transfer by itself realize the one-simple physical target.

[Checker](../../../scripts/offshell11/p05_full32_radical_pair_index.py) and [receipt](p05_full32_radical_pair_index-20261203.json), SHA-256 c1fed5aabe55513eda68506187d4e5efa0ec26dc9aabeab568a2568353c23ced. Projected indices in the controls are computed independently from the valuations of maximal minors. The proof above is for finite lattices; replacing ranks by Fredholm indices in general Hilbert lattices needs separate range and duality arguments.
