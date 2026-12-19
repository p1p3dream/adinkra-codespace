# Bounded preflight for the full-residual N[3,1] contraction

This is a resource preflight for the physical coefficient \([t^6h^2]N(t,h)\) of the full residual. It does not rerun \(N[2,1]\).

Exactly four slots switch once, since two double slots are required. The singles are two of the six radical theta positions and both active theta positions. Choose the doubles among the other eight slots, giving \(15\binom82=420\) patterns per input monomial. For the conditional frame moment split
\[
 \mathbb E[n^6 m_i m_j]
 =\big(\delta_{ij}\mathbb E[n^6]-\mathbb E[n^6 n_i n_j]\big)/8 .
\]
In the conditional subtraction one can set \(m=n\) in the Clifford product: each doubled slot then contains \(\Gamma_0\Gamma_n\Gamma_1\Gamma_n=-\Gamma_0\Gamma_1\), independent of the unit transverse axis. This reduces the latter term to a fourth sphere moment on the four singles. The checker premerges the identical fourth- and sixth-moment index tuples and checks the sixth trace on every transverse quadruple.

A second exact reduction folds each completed seed into the signed Spin(9) quotient before handling the next seed. The eight generators \(\Gamma_2\Gamma_j\) for \(3\le j\le10\) anticommute pairwise up to the central sign and square to \(-1\). The global sign is trivial on twelve spin slots. The literal projective group has 16 index-permutation representatives and a 16-element sign-only kernel. A bra term is replaced by its signed monomial orbit representative, or discarded if its stabilizer acts negatively. This is allowed because the ket is the **full** \(H\)-invariant \(D^*r\), not a coordinate probe. The group is compact and the orbit quotient does not change its pairing.

The bounded preflight ended before the cofactor evaluator. It completed all 3,360 position patterns, peaked at 805,496 merged raw terms per seed, discarded 2,578,523 seed terms on the signed-orbit screen, and kept 2,013,328 nonzero folded bra terms. The literal top, harmonic top, and separate cofactor request counts are respectively 2,997,528, 5,840,724, and **4,023,456**. The last exceeds the declared request cap of 450,000, so no \(N[3,1]\) value was evaluated. Elapsed time was 155.25 seconds, with maximum RSS 4,292,296,704 bytes. This was a preflight stop, not an out-of-memory failure.

The exact bounded continuation is to make the harmonic and cofactor stages streaming. Group raw \(Tq_0\) terms by the theta word and spectator; repair each active lambda-degree-four polynomial by \(H_4\) in its own group, and emit only a bounded chunk of signed cofactor requests. These groups do not mix under the harmonic projector. There are at most \(\binom{19}{4}=3876\) active lambda monomials per group. The linear source gives at most one request per monomial because \(C\) is a signed permutation; the four possible active insertions each admit at most four disjoint \(C\)-pairs in the eight-letter word. Thus one group emits at most \(3876(1+4\cdot4)=65892\) mergetable contributions before cancellation. A shared modular cofactor cache can serve the successive chunks; sum the exact modular partial contractions. This avoids ever holding both the full harmonic polynomial and the full cofactor request dictionary. Its runtime is not certified by this preflight. No continuation or larger-cap run was started.

[Receipt](p05_full32_nonminimal_metric_mixed_t6h2-20261203.json). Checkers: p05_full32_nonminimal_metric_mixed_t6h2.py and its C++ merge kernel.
