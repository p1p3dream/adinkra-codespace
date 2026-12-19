# Four gravitino wave partners and the three-vector/one-tensor obstruction

2 December 2026. The [reduced-symmetry \(40|40\) character floor](six-paired-gravitino-preflight-20261202.md) admits three gauge vectors and one gauge two-form under its stated assumptions. The four actual vector partners of the untilted gravitino pair do not admit that local potential presentation. Their ordinary external two-form curvature has rank six, and one source two-form, even before imposing its own Euler equation, can supply at most three under a regular 5D Lorentz-covariant readout into the ordinary wave equations.

## Fixed partner extraction

Use \(p_7=0\) and the literal [component gauge](p05_doublet_gauge_spin32-20261202.md). Starting from the external gamma-traceless gravitino quartets with enhanced Cartan eigensigns \((+,-,-)\) and \((+,+,-)\), apply the fixed archived fermion-to-boson arrows modulo actual gauge. For a cyclic oriented external screen \(i,j,k\), put
\[
\begin{array}{lll}
 H_i^+=e_i\odot z_1,& A_i^+=e_i\wedge\bar z_2\wedge\bar z_3,
     &T_i^+=e_j\wedge e_k\wedge z_1,\\
 H_i^-=e_i\odot\bar z_3,& A_i^-=e_i\wedge z_1\wedge z_2,
     &T_i^-=e_j\wedge e_k\wedge\bar z_3 .
\end{array}
\]
Here \(\odot\) is the unnormalized symmetric sum. Superscripts label the two enhanced Cartan copies, not opposite stabilizer weights: both copies lie in signed \(+1\).

The exact image planes give the four spin-one families
\[
  A_i^+,\qquad \mathrm i H_i^++T_i^+,\qquad
  A_i^-,\qquad -\mathrm i H_i^-+T_i^- .
\]
No coefficient was fitted to a source presentation. Each family maps back to rank-four physical spin-\(3/2\) curvature through the fixed charges. The planes, ranks, and phases agree at \(P=e^0+e^1\) and the rotated and rescaled holdout \(P=5(e^0+e^2)\).

On these 12 even waves, the ordinary one-form curl has rank 12 and the external two-form curl has rank six, split \(3+3\) between \(z_1\) and \(\bar z_3\). Neither is a gauge artifact: the curl readouts annihilate the literal bosonic gauge maps. For the metric vectors of the two mixed partners the old curvatures obey
\[
  G_T^+=-\mathrm i *F_H^+,\qquad G_T^-=\mathrm i *F_H^- .
\]
The two tensor triplets are independent even though each is correlated with its own metric vector triplet.

## Obstruction at the floor, even with a coupled source kinetic

Assume a linear translation- and external 5D Lorentz-covariant map of potentials, regular on the shell, after any regularly algebraically eliminable auxiliaries have been eliminated. Internal mixing coefficients may be arbitrary; there is no fixed external vector. At this order such a readout is a momentum symbol built from \(p,\eta,\epsilon\) and coefficients regular in \(p^2\).

For a vector \(a\), the only two-form potential symbol is a scalar function times \(p\wedge a\). An epsilon term would repeat \(p\), so it vanishes. This contribution has zero tensor curvature. Thus in the floor presentation it remains to ask whether the **one** source two-form can generate both old tensor triplets.

Let \(G=p\wedge B\) for an arbitrary source two-form, without assuming a source tensor Euler equation. An old tensor potential can receive \(B\), \(p\wedge\iota_{p^\sharp}B\), or \(*(p\wedge B)\) times scalar functions. The middle term has zero curl. At null \(p\) each old tensor curvature is therefore
\[
 G_\alpha=a_\alpha G+c_\alpha D G,\qquad D G=p\wedge *G.
\]
Since \(p\wedge G=0\), the Cartan identity gives \(\iota_{p^\sharp} D G=0\) at null \(p\). Also \(D G\) is Hodge dual to \(\iota_{p^\sharp}G\) up to sign, and vanishes exactly when that contraction does. Thus:

* If some \(a_\alpha\ne0\), the **old** Euler equation \(\iota_{p^\sharp}G_\alpha=0\) forces the source \(G\) to be coclosed. Then \(D G=0\), and only a single common three-dimensional tensor triplet is available.
* If all \(a_\alpha=0\), the entire image factors through \(D G\), again one triplet of dimension three.

Both cases are incompatible with the literal rank six. The checker verifies rank six for the unrestricted exact source curvature, rank three for the contraction and for the parity-odd map \(D\) on that space, their equal kernels, and coclosedness of the parity-odd output at both points. This closes the three-vector/one-tensor readout under the specified assumptions without assuming that a future source action decouples its vector and tensor equations.

A further conditional check applies if the four source potentials are assumed to propagate as independent ordinary Maxwell or massless two-form waves. For a standard source two-form, the only vector potential symbol is a scalar function times \(\iota_{p^\sharp}B\); its curl vanishes at null \(p\) by \(\iota_{p^\sharp}(p\wedge B)=0\). With \(r\) source two-forms the one-form and two-form curvature rank bounds are then \(3(4-r)\) and \(3r\). No \(r\) meets both 12 and 6 in this narrower source-wave class. This second statement is not asserted for exotic coupled source Euler operators.

## Why the wave Hodge map does not repair the floor

If \(G=*F\) is a closed tensor curvature on a wave, one can take a fixed vector \(n\) and recover
\[
 B=\frac{\iota_n G}{p(n)} \pmod{p\wedge\Lambda}
\]
where \(p(n)\ne0\). This uses the exact identity \(p\wedge\iota_nG=p(n)G\). The denominator is hidden if \(p_0=1\) and \(n=e_0\). In the rescaled holdout the unnormalized numerator gives five times the desired curvature. This is a wave chart, not a regular Lorentz-covariant local potential map. See also [Henneaux, Lekeu and Leonard, §1](https://arxiv.org/pdf/1909.12706) for the general distinction between local curvature duality and nonlocal potential duality.

A different parent could retain genuinely independent tensor gauge directions and impose duality by equations, rather than substituting a vector for an old two-form potential. The two independent curvature relations above are exact targets for such a parent. Neither its supersymmetric action nor any auxiliary variation has been supplied. This result does not exclude charts with inverse momentum, singular eliminations, changed gauge complexes or larger parent systems, and does not redo the finite-tilt orbit.

[Receipt](p05_doublet_four_partner_locality-20261202.json): 9ebaa64d786e47906e375dcb868884825d5618fae9446508f9a3e8a19e34ab80. Two runs matched byte-for-byte.

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_four_partner_locality.py
