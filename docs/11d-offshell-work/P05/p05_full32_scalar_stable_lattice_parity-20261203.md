# Unramified stable-lattice parity excludes the simple-wave determinant target

On the fixed generic cubic scalar carrier, no change to a free, strictly charge-stable, algebraically opposite-covariant lattice can give **exactly 256 simple null factors and all other factors units**. The reference determinant order is \(0\bmod512\) in the physical normal parameter \(\delta\), and such lattice changes preserve that residue. The target determinant order is \(256\bmod512\).

## Where the two factors of 256 come from

Work over the unramified DVR \(R=\mathbb C[[\delta]]\) on \(p_+(\delta)=k+\delta\ell\) and \(p_-(\delta)=-p_+(\delta)\). Let \(L_\pm^0,L_\pm\) be two pairs of free, commensurable lattices in the **same** generic charge representations. Assume the charge action preserves all these lattices. Put \(C_\pm=L_\pm^0\cap L_\pm\) and use the signed enlargement index
\[
 i_\pm=\operatorname{length}_R(L_\pm/C_\pm)
       -\operatorname{length}_R(L_\pm^0/C_\pm).
\]
Every finite quotient here is charge-stable. Its successive \(\delta\)-adic layers at the closed point are modules for the sixteen nondegenerate active charges. On either sign their complex Clifford algebra is \(\operatorname{Mat}_{256}(\mathbb C)\). Their vector-space dimensions, and thus the lengths and signed indices, are multiples of 256. This uses strict field-level charge closure on the lattices or on the actual field quotient; a relation holding only on Euler solutions is not enough.

For the same generically invertible opposite pairing, a change of lattice changes determinant order by \(-i_+-i_-\). The signs come from choosing each new lattice basis in the reference generic frame; enlargement corresponds to a negative basis-determinant order. One index per sign is needed because the form pairs opposite, not equal, momenta.

## When the opposite indices agree

Choose the complex continuation of the boost that reverses the time direction and the spatial direction of the two null legs. It sends \(k,\ell\) to \(-k,-\ell\), so sends \(p_+(\delta)\) to \(p_-(\delta)\) at **unchanged** \(\delta\). Its spin lift is a constant invertible linear map, including the usual \(i\) on spinorial sectors. It preserves valuations. If the reference and replacement lattices carry this opposite transport, with the generic comparison in the same covariant frame, it identifies the two intersections and their finite quotients. Therefore \(i_+=i_-\), and the paired determinant shift is a multiple of 512.

This holds for genuine algebraic Lorentz-covariant real lattice presentations with strict quotient charges, pulled back to the two traits. The real connected Spin group is Zariski dense in its complexification, so polynomial or rational covariance identities extend to the complex opposite element. Regular covariance of the lattice presentation, not just a covariance statement for the generic vector space, is required. For a raw saturation it is enough that the raw lattice and the generic subspace are transported; the intersection is then transported. An identification between different generic presentations must be transported as well, rather than chosen independently at the two signs.

Reality by itself is insufficient, as is covariance only under a future-preserving real group on separately chosen future and past germs. Complex conjugation of the real polynomial momentum coordinates does not reverse a real momentum. Such weaker hypotheses do not imply equal opposite indices.

## Descent from the ramified calculation

For a lattice descended from \(R\), \(\delta=s^4\) multiplies its relative lengths and determinant orders by four. For the scalar reference, the generic cubic complement-paired subspace descends by the same fourth-root/normalizer test as the selected projector: the opposite operation preserves the whole set of paired bands. Its raw saturated lattice also descends. Indeed, its quotient in the unramified raw free lattice is torsion-free and hence free over the DVR; finite flat base change preserves that quotient and leaves the image saturated. It identifies the resulting lattice with the generic image intersected with the ramified raw lattice. The same reasoning applies to a replacement that is actually given unramified.

The archived cubic determinant order is a multiple of \(65{,}536\) in \(s\), hence a multiple of \(16{,}384\) in \(\delta\). Its proof applies to every invertible opposite Ward form on that generic representation in the reference lattice, not just a particular kinetic. Thus the comparison allows changing the generic form as well, provided it remains in that reference class. The required 256 simple normal zeros would give determinant order 256 in \(\delta\), which the paired shift of a multiple of 512 cannot produce.

On the \(s\)-cover alone the same length argument would only give 512 as an \(s\)-order paired modulus; the target 1,024 would pass that weaker test. Descent strengthens the modulus to 2,048 in \(s\). Stability under a deck transformation alone does not establish unramified lattice descent in a ramified cover: the ideal \(s\mathbb C[[s]]\) is deck-stable but is not the base change of an integral fractional ideal of \(R\).

## Explicit local counterexample when opposite transport is absent

Let the plus model have a real graded active simple \(S_{\rm act}\) and radical exterior factor \(\Lambda^\bullet\mathbb R^{16}\), with the radical charges given by the active grading times insertion plus \(\delta\) contraction. Let \(P\) be total parity and set \(Q_-=P Q_+^T\) on an independent opposite copy. It has the opposite Clifford square. The reference opposite pair \(K_+=I,K_-=P\) is perfect and satisfies the two formal Ward identities. On the plus side alone shrink the vacuum summand \(S_{\rm act}\otimes1\) by \(\delta\), leaving every positive exterior grade unchanged. This lattice is charge-stable: the only arrows back to the vacuum have an explicit contraction factor \(\delta\). Keep the minus lattice unchanged. The two indices are \(-256,0\). The restricted identity pairing has exactly 256 simple zeros, despite both sides being unramified and charge-stable. This local pair does not carry the required opposite lattice transport and is not offered as a Lorentz-covariant physical model. It shows why that hypothesis cannot be omitted.

## What actual gauge can and cannot change

If an actual gauge presentation has a free, strict field quotient in the same generic carrier, and that quotient lattice has the same algebraic opposite transport, simply apply the test to the quotient lattice. Adding gauge pairs by itself does not evade the residue. If gauge changes the generic representation or creates a generically degenerate pairing, the comparison determinant above no longer applies. A nonsaturated gauge can leave torsion and change special-fibre Euler and gauge cohomology; the test still constrains a transported free quotient with the same generic data, but it does not identify that free determinant with the full physical cohomology of the gauge complex. A solution-only identification, changed kinetic pole criterion, or a genuinely different generic carrier also requires a new test.

The checker binds the reference determinant and active wave receipts, performs the modulus arithmetic, and verifies the Ward signs and asymmetric shrink in a compact analogue. No carrier-sized matrix is built.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_stable_lattice_parity.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_stable_lattice_parity-20261203.json

Receipt SHA-256: d963abe0886c03dd7ffff352af8785f77cc4228c06461fb3ee4506703d13d313.
