# Independent audit of the two positive thresholds

## Exact lowest-compact vanishing

At the authenticated gravitational point, write \(s\) for any even
source left mask, \(t\) for the output left mask, \(M\) for the creator
wedge, \(F=\mathrm{fold}(M)\) for its singleton pair set, and
\(D=t\mathbin{\mathrm{xor}}s\). The compact pre-mask is \(p=t\mathbin{\mathrm{xor}}F\).
The raw seed and the tested output both have odd raw count. At the same
radical lambda grade their radical exterior masks therefore have equal
parity. Their folds differ by \(D\), so \(|D|\) is even.

A singleton pair survives both signed Clifford factors only on
\(t_b=s_b\). Its orientation is uniquely low if both are zero and high
otherwise; with its metric dual it contributes 2. The signs from
reordering the mask and reversed mask give
\((-1)^{\binom{|F|}{2}}\), which cancels the lower-bit sign from \(F\)
in \(p\mathbin{\mathrm{xor}}s=F\mathbin{\mathrm{xor}}D\). A pair selected
in both letters contributes \((-1)^{D_b}\). The two Clifford factors
\((2c)^j\), the canonical grade ratio and the reversed-word orientation
have product \(-4\) for each odd \(j\). Hence for fixed \(F\) the
weighted sum over low grade representatives is
\[
 -4\,2^{|F|}(-1)^{\sum_{b\in F}|D_{<b}|}
 \sum_{\substack{J\subset F^c\\|J|\le(7-|F|)/2}}(-1)^{|J\cap D|}.
\]
The complement of \(J\) in \(F^c\) preserves the sign because \(|D|\)
is even. It pairs the lower and upper halves because \(|F^c|\) is odd.
The full sum is zero for \(D\ne0\), and \(2^{8-|F|}\) for \(D=0\).
Thus the coefficient is exactly \(-512\) on the diagonal and zero
off it. On that diagonal \(p=s\mathbin{\mathrm{xor}}F\) has odd parity.

The diagonal condition is local on each of eight pairs: no other pair
can repair a flip of that pair's compact bit. A contributing monomial
in the local vacuum projector contains an even number of spin
letters, and the block itself has even total degree. Thus it also
contains an even number of right exterior letters. Consequently the
left and right spectator parities cancel across groups. Reordering
the radical exterior basis to grouped pairs changes signs by a
diagonal conjugation, not support. The odd partial trace is one half
the difference of the two ordinary tensor products of local traces.
The unweighted trace is \(8I/16\) per pair. The weighted trace is
\(8/16\) times a signed permutation, with local images
\(00\leftrightarrow11\) and both singleton states unchanged.
Globally its support permutation is
\(m\mapsto \neg\operatorname{reverse}_{16}(m)\). The normalized
prefactor is \(-512(1/2)(8/16)^8=-1\), so the operator on this
diagonal is \(-I+R\) with the signed reflection \(R\) of the checked
paired table.

At grade \(r\) the full literal seed support lies between mask sizes
\(5-r\) and \(11+r\), inclusive. Both possible input masks for output
count \(d=1\) or \(3\) miss this interval: the direct mask has size
\(16+r-d>11+r\), and the reflected mask has size \(d-r<5-r\).
This applies to all output masks and every source \(s\) in the
even left space, and hence to the full compact 44 and 84, not
merely one high vector at one chart point. The independent
[lowest audit](lowest-audit.json) verifies all 512 exact local
trace cells, all 1,640 admissible parity classes of the compact
sum, all 714 low-count radical grade/dual pairs, and the full
literal seed support receipt. The exact signed seed reflection
receipt additionally verifies that \(R\) acts as minus identity
on every one of the 216,712 support entries. That stronger
reflection statement is not needed for the pole-support bound.

## From a regular symbol to the image C

The [source qualification and Ward proof](canonical-Hom-and-Ward.md)
identifies the exact low-grade Clifford symbols as \(D_5\) Hom
evaluations over \(\mathbb Q(c)\). Only the actual positive deck
half-trace and the pinned reference-to-trait dilation are used.
On the bottom boost \(\mu=-5\), positive descent retains odd raw
counts with exponents \(d-5\). The half-trace equals the low
representative on those counts and kills even counts; no
anti-invariant family was added. Both allowed negative powers
vanish by the preceding exact calculation. Complete compact-valued
evaluation on the dense gravitational orbit is faithful, so
the vanishing holds for polynomial cochains, not only on a
finite roster of scalar evaluations. Ward propagation carries
regularity to every source input. Actual deck and root-chart
descent then give a regular selected section of the punctured
neighborhood, and the documented saturation/reflexive
prolongation puts it in the genuine \(S\) at the vertex.
Regularity outside the ambient localization and vertex local
freeness are not needed.

The exact amplitude-one symbols have the same count-five
residue \(-2\bmod65521\). For the TT case the independent
[terminal proof audit](tt-terminal-proof-audit.json) checks the
776 addresses and signed sums from the original proof. For the
form case the independent [source and reuse audit](form-ordinary-audit.json)
reconstructs the canonical symbol at all 84 compact PBW inputs,
compiles 2,193,767 nonzero source leaf contributions and matches the
776-key weight bank before reusing the same authenticated raw terms.
The ratio between the two original banks is 58880, giving 64956
and 17468 before amplitude division. The denominator units are those
of the actual finite Clifford, projection, archive and normalized
detector models; no modular inversion of an unknown characteristic-zero
kernel is used. Thus specialization proves the coefficient of the
explicit exact cochain is nonzero over the corresponding
characteristic-zero field. The compact detector annihilates all
genuine incoming boundaries and is normalized on the ordinary
first normal, so it detects the actual image \(C\). Faithful
base change transfers the constituent inclusions over
\(\mathbb Q(c)\) back to the field of definition. This does not
identify the transient modular kernel with an exact kernel.

## Threshold conclusion

The positive constituents are 91960 = \(44[3]\) and
181545 = \(84[4]\). The earlier exclusions of 28798 = \(44[2]\),
157696 = \(128[3]\), and 58344 = \(84[3]\), together with
momentum multiplication, give lower bounds \((3,4,4)\).
The actual charge arrows carry either included \(44[3]\) or
\(84[4]\) onto \(128[4]\). This supplies the remaining upper
bound and proves the actual thresholds are \((3,4,4)\).
The 11 missing rotation summands total 329,273 dimensions.
These conclusions are for the archived selected 117 model,
the actual ordinary comparison and the specified saturation,
not an arbitrary quotient of cochains or an assertion about a
different gauge specialization. No raw values were regenerated.
