# Sixth invariant Cayley coefficient in the literal divided edge

Use Ω=21P44−11P84 in the marked active frame, with ordinary normalized norm 231/2, and the previously sealed pure invariant trace and signed charge dual. Its coefficient in pr₈(K²) is 5/11. In the same-section opposite frames Ω is sharp-even and constant under axis reversal. Under the fixed scalar beta Gram S, the Ω component of the sixth normalized even difference is therefore
$$
 [E_6]_Ω=(2c_6-5/539)Ω,qquad E=M_--(M_+^\dagger)^{-1}S .
$$
This uses b₃=1/7 and no lower Ω coefficient through order five. All g choices are scalar. At this order they multiply only the lower scalar, K, or J data, and cannot change the forced Ω term. Its normalized trace is −15/14, so strict Ω cancellation requires c₆=5/1078, not c₆=0. This is an independent condition from H4, whose target and functional are different.

## Literal δ⁵ charge projection and constant lifts

For actual active labels on the chosen curve (q_{\alpha,i}=S_i), (q_{\beta,i}=s^{-1}S_i). The label-dependent linear N occurs only for radical labels, which do not enter the active metric dual. In the active sum the higher q jets are scalar multiples of one-sided S_i. The checked raw marked identity
$$
 \sum_i[S^i,Ω]S_i=-16Ω
$$
follows from the Clifford sandwich on grade eight and is verified on every native matrix cell (the paired trace against Ω is −1848). Applying the normalized Ω charge dual to the literal δ⁵ upper coefficient thus yields the Ω coefficient of E6 plus one half the lower Ω coefficients convolved with the nonconstant 1/s jet. Those lower Ω coefficients vanish, so the literal projected result is 2c₆−5/539 under the same historical/cochain transport hypotheses. Bound constant lower lifts give the same answer, since they are orthogonal to Ω and any inherited one-sided active correction still projects proportionally to Ω. Arbitrary nonconstant lifts could themselves add higher Ω tails, and a generic single raw cell does not enjoy this full-dual cancellation.

## Count and cached mixed terms

Sixth order obeys d−u=2k and k+u+n=6, giving 28 raw coarse count classes. The grade-eight invariant selects eight common left theta rails. In the exact resummed left exponential these come with the prefactor ((1+z)^{-4}) (including higher left contractions), z=qxy. Including lambda scaling and h right-theta spectators gives ((1+z)^{-6} t^h), (t=1-z/3+z²/5-\cdots). Its coefficients at n=0,1,2 are
$$
 1,\quad -6-h/3,\quad 21+11h/5+h(h-1)/18.
$$
Only h=0 occurs at n=2. This gives the following selectors:
- n=0: seed k=0..6, eight left rails plus four directional spectators, 25 left count patterns / 175 right/lambda splits. This is a genuine new quartic spectator average and is **not evaluated here**.
- n=1: seed k=0..5, eight left plus two directional spectators, 15/50 patterns. Reuse the exact fifth n=0 records grouped by h=rd+ru and multiply by q_phys(−6−h/3) before joining. An unweighted fifth zero would not alone justify this. The independent archive-only Rust join verifies each h subtotal for h=0,1,2 equals zero, so the reused n=1 sum vanishes exactly.
- n=2: seed k=0..4, eight left no directional spectators, 5/5 patterns. Reuse the admitted quartic grade-eight subtotals times 21 q_phys²=84; their sum is zero.

Do not multiply the n=1 reweight by q_i at its off-radius samples and then reuse a quadratic-only cubature; q_phys=−2 is pulled out on the sphere. The actual inverse-coordinate up sign, right/exterior ordering, and paired opposite phases are already contained in the cached records, and the remaining total directional degree is even. No additional opposite sign multiplier or physical replay is appropriate.

The archive-only cached join is src/bin/omega_cache.rs and omega-cache.json. It reads the SHA-pinned fifth node records and quartic receipt, not seed values or sixth raw data. The n=0 conditional discriminator still requires its own qualified source/input and authorization.
