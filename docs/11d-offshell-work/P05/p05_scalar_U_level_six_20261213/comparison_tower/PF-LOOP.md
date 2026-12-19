# Every allowed diagonal spinor transfer occurs

Use doubled coordinates, the compact form for traces and the
[transverse derivative](TOP-FOUR.md) for the application. Let T be
any irreducible Spin(9) module, S its 16-component spinor factor
(i.e. the spinor of Spin(9), independent of T). The constituents
of S tensor T are G=T+epsilon with each entry shifted by +1 or -1,
retaining precisely the dominant weights. There is no multiplicity.
Fix Clifford multiplication on S in direction nine, with +1 on
the Spin(8) half-spinor of highest weight 1111.

On the diagonal block G, the eigenvalue on its Spin(8) branch mu is

    (-1)^(number of negative shifts) P(mu) / P(T+1111),
    P(mu) = (mu_1+6)(mu_2+4)(mu_3+2)mu_4.

In particular the loop is nonzero precisely when G_4>0. This is
the last coordinate, not a name for a blade channel.

## Why only one scalar has to be determined

The vector tensor rule gives a copy of G exactly once for G_4>0
and none for G_4=0: the zero weight contributes once and the last
negative vector shift reflects back with negative sign exactly
at that wall. The epsilon contraction of four rotation generators
leaving one free index gives such a vector operator. Its ninth
component is the Pfaffian of eight rotations, central for Spin(8).
By the [shifted Pfaffian argument](PFAFFIAN606.md) in rank four
its scalar on mu is a fixed nonzero multiple of P(mu). Indeed
the central eigenvalue has degree at most four with nonzero top
Cartan product, is shifted Weyl invariant by the reflected Verma
highest-vector identity, and changes sign under a single coordinate
reversal. In shifted variables it must be odd in every coordinate.
Branch mu=G shows nonvanishing for G_4>0. Thus on G the compressed
gamma has eigenvalues alpha_G P(mu), with alpha_G yet unknown.

## Signed restriction and inversion

Trace gamma on the multiplicity space of each Spin(8) type mu.
Before decomposing into G's the signed character is
(S_plus - S_minus) times the restriction of T. For dominant mu
of compatible parity, minuscule multiplication gives

    product_i (1_{mu_i-1 in I_i} - 1_{mu_i+1 in I_i}),
    I_i = [T_{i+1},T_i] for i<4, I_4=[-T_4,T_4],

with step two in each interval. This follows since a predecessor
is mu minus a spin shift, the product of shift signs records the
chirality, and the interlacing intervals already imply dominance.
For mu_4>0 the fourth factor forces mu_4=T_4+1. Moving left,
the alternative lower endpoint T_{i+1}-1 contradicts dominance,
so only mu=T+1111 survives with sign +1. At zero the trace is
zero and for negative last coordinate it reverses sign.

After decomposition the same trace is P(mu) times the sum of
alpha_H over interlacing parents H. Take mu=G with G_4>0.
In a run of equal coordinates of T the shifts on G end in k
minus signs. Interlacing H has k or k-1 final minuses if k>0,
only zero if k=0: H_i >= G_i >= H_{i+1}. Across runs the gap
in T is at least two, imposing no further constraint. A zero run
has only plus signs; no parent with H_4=0 enters. This triangular
system has the displayed solution: the signed parent sum cancels
within any run with k>0, and for all plus signs gives 1/P(T+1111).

## Checks and consequence

[Exact check](ten_pf_loop.rs) compares ordinary and signed
restrictions on [10,709 rows](ten_pf_loop.log) across 214 tails,
with 1,650 nonzero diagonal blocks. Dropping the signs fails for
each of the 212 tails with more than one positive loop. The three
3111 controls recover squared block norms 9856/9, 35200/63 and
8064/11 for spectators 2000, 2200 and 4000 respectively.

For a channel G with positive last coordinate the mixed pairing
on incoming multiplicities is now perfect on ALL feeders, since
each diagonal scalar is nonzero. With p feeders and u available
slots the two kernel dimensions sum to at most p and at least
2p-u. Hence u>=p. No assertion about off-diagonal edges is
needed for this inequality.
