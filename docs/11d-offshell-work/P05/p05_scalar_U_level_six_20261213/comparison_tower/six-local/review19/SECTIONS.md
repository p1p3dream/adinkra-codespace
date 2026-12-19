The isotypic-section fix for the last support: hand stress. It closes my Step-5 gap. No runs.

## Why the fix works (re-derived)

Let T : L^(x)3 (x) 20D2 -> 10bar D1 be T(a,b,c,z) = X(a)X(b)X(c)z on ORDERED triples. Step 4 shows T = 0.

1. **First section.**
   - U = the 64 (x) D1 isotypic summand of L (x) 20D2. 6 is minuscule for SU(4) and D1 x D2 is multiplicity-free, so it appears once.
   - The first map is the sum over tau of CG_tau (x) M_tau. On U every CG_tau with tau != 64 D1 vanishes, so both 6-intermediates (6 D1 and 6 D3) are killed.
   - X maps U ONTO 64D1 (x) im M(20->64).
2. **Spanning.**
   - (a, b, w) -> X(a)X(b)w is trilinear. Every element of L (x) (64D1 (x) im M) has the form sum_j b_j (x) X(u_j) with u_j in U.
   - So T = 0 on L (x) L (x) U gives X(a)X(b)w = 0 on all of L (x) [L (x) (64D1 (x) im M)].
   - This is the step the exterior domain could not do; the ordered domain makes it legitimate.
3. **Second section.**
   - U' = the 45bar (x) D0 isotypic summand of L (x) 64D1, again of multiplicity one.
   - On U' the CG projections to 15 D0 and 15 D2 both vanish. 15 differs from 45bar as a Spin(6) type, so the D0 coupling no longer matters.
   - **This kills the same-coupling 15 D0 path I flagged.** The separation is by the intermediate isotype of the step's DOMAIN, not by the final recoupling.
   - The map is onto 45bar D0 (x) M(64->45bar) im M(20->64).
4. **Last step.**
   - The 10bar component of L (x) 45bar D0 is CG (x) M(45bar->10bar). The CG is nonzero: 10bar is in 6 x 45bar (neighbours) and D1 is in D1 x D0.
   - Hence M(45bar->10bar) M(64->45bar) M(20->64) = 0.
5. **Rank.**
   - im M(20->64) = ker(64->84) has dimension t. Joint injectivity of 64 -> 84 + 45bar makes the 45bar block injective there, and 45bar -> 10bar is invertible.
   - So the product has rank t >= 1. Contradiction.

**Step 2 by the same device.** Restrict L (x) 10D3 to its 15 D2 summand, which is onto, then apply the nonzero CG L (x) 15D2 -> 10bar D1. So I != 0 on ordered pairs.
- The word on 10D3 -> 10bar is antisymmetric in (a,b), since the momentum is a Spin(6) singlet and cannot reach 10bar.
- Hom(Lambda2 L (x) 10D3, 10bar D1) = 0: the channels are 15 x D2 (no 15 in 10bar x 10bar) and (1 + 20') x D0 (no D1 in D0 x D3).
- So the word is 0, and I (x) BA = 0 with I != 0 gives BA = 0. Correct.

## What remains to state for a sealed note

- **(a) Where the hypotheses come from.** The three hypotheses (64 -> 84 + 45bar jointly invertible, 20 triplet -> 64 equal to ker(64 -> 84), 45bar -> 10bar invertible) are what "D = 0 on dual hook16" forces. Write that derivation in the note.
  - The D != 0 branch must be closed separately, or shown impossible. Is it already, e.g. by the hook-kernel five-face argument of SIX-FACES?
- **(b) Step 1 ("175 = 86642", shared image of 10 D3 and 6 D3 in 15 D2).** Cite the five-height row and the extremal-slot restriction explicitly. Step 3 depends on it.
- **(c) Multiplicity one.** One sentence that 6 is minuscule (so 6 x tau is multiplicity-free) and that Spin(3) products are multiplicity-free. Every section step uses this.

Verdict: with (a) to (c) written down, this is a valid exclusion of the y = t face, hence of 45,44,28,27,19,18 in the D = 0 branch.
