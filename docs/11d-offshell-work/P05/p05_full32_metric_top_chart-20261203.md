# Separating chart for the compact closed metric top; literal source mismatch

**Result.** The actual closed target has a separating 42-row chart, with seven diagonal rows representing \(J\) and 35 complementary rows. However, the bound raw cofactor representative used in the recent contractions does **not** pass the claimed closure or diagonal test. Its row reads cannot be treated as the coordinates of a closed class.

## The chart on the genuine quotient

The active quadric is \(q=\sum_{j=16}^{31}\lambda_j^2\). At \(a=e_{16}+i e_{18}\) its gradient is nonzero. The 36 literal compact Lie generators have a 15-column tangent minor of residue 128 modulo 65521, with \(i=24297\). The tangent is contained in the 15-dimensional quadric tangent, so the orbit is open and evaluation at \(a\) is injective on the equivariant polynomial quotient. Nothing is inferred from evaluation on a smaller Cartan orbit.

The four commuting spin planes are \((3,9),(4,6),(5,7),(8,10)\) in the archived zero-based gamma frame. Project onto their signed eigenspaces with \(\prod_j(1-i\epsilon_j J_j)\). The compact line stabilizer contains \(J_1+J_2,J_1-J_3,J_4\); on \(a\) their eigenvalues are \(0,0,-i\), respectively. Homogeneity in the four active lambdas therefore reduces the evaluated tensor to 11,176 weight coordinates. The exact Gaussian stabilizer has dimension 21. Splitting it by the relative torus weights preserves its equations and gives the sparse implementation.

The 103,192 rows include all 316 literal active-contraction equations in these weights. Sparse elimination gives rank 11,134, with good-prime minor 60469. Every equation was tested on all 42 nullspace vectors. The separately proved characteristic-zero dimension of the genuine quotient target is 42. Injectivity of evaluation and the minor make the evaluated kernel exactly that target, rather than a larger formal fibre. Since the minor is a unit at the chosen prime, solving for its pivot coordinates from the 42 free coordinates gives the corresponding local exact basis.

On this basis \(J\) is literal substitution \(v=a\), of rank seven. The first seven selected rows separate its output. Appending 35 independent literal rows gives chart rank 42, with pivot-ordered determinant 25329 modulo 65521. In these coordinates \(J\) is read by the first seven entries. The receipt fixes the eigenbasis choices, free indices, Majorana evaluation rows, and their matrix.

## Specific blocker in the source identification

Use the bound raw transverse cofactor representative \(F\), \(f=-T(\Theta_v F)\), and the raw diagonal candidate \(-Tq_0(K\partial_{\lambda,v}F)/4\), with the same independent spectator and left exterior signs as the saved witness. All 42 literal chart rows were evaluated. The known off-diagonal witness reproduces raw \((11126,20726,55921)\) for target, candidate, and difference, hence residual 600 after the archived \(-1/16\) metric factor. The first six diagonal differences are zero, but the seventh is not:

| Lambda and spectator | Exterior word | Raw target | Raw candidate | Raw residual |
|---|---|---:|---:|---:|
| \(a,a\) | \((1,4,5,8,12,15,25)\) | 64980 | 35001 | **29979** |

For this row the sole contributing \(K\) pair in the top word is \((8,25)\), with coefficient and wedge insertion sign both positive. At the same pure point, the two raw six-theta coefficients obtained by appending 16 and 18 to \((1,4,5,12,15)\) are 24069 and 32374. The independent integer reference evaluator reproduces both. Their contraction is
\[
(q_0 F)(a)_{(1,4,5,12,15)}
   =24069+24297\cdot32374=35542 \pmod{65521}.
\]
Thus the nonzero diagonal difference is exactly the residual \(-Kq_0F\), not an artifact of selecting complement rows. Also \(\Theta(e_{17})=-\theta^0\); since \(q_0\Theta(e_{17})=0\) on this active slice and the adjustment is a \(q_0\) image, \((q_0r)(a,e_{17})_{(0,1,4,5,12,15)}=29979\) in the raw scale. A nonzero value at this pure point cannot be removed by changing the polynomial representative by an element of the one-quadric ideal. The corresponding archived-scale diagonal residual is 43172.

The prior diagonal cancellation argument needs a cochain identified with a genuinely \(q_0\)-closed \(F\), including its literal off-diagonal conventions. This test does not determine whether that requires a transport, a corrected representative, or a correction to the archived circuit. It does rule out treating the present bound raw read as that closed source. No allowed-image membership assertion, coefficient replay, or modification of the \(A_6/Y_5\) constraints follows.

[Chart and literal read receipt](p05_full32_metric_top_chart-20261203.json); checker `p05_full32_metric_top_chart.py` and sparse kernel `p05_full32_metric_top_chart.cpp`.
