# Cubic Maxwell gate: the 165 and 3003 target cohomologies

At order three the closed defect is in lambda^4 theta^10. This is the actual grade of the 1386-component comparison. For the branch w0=0, w1=g(i_p v) and the second correction chosen on the previous input span, the three possible representation types are bounded in p05_117_thirdjet_type_budget_20261208.md.

| Type (orthogonal weight) | Koszul dimensions, exterior degrees 11 -> 10 -> 9 | Incoming rank lower bound | Outgoing rank lower bound | Upper bound on middle homology |
|---|---|---:|---:|---:|
| 165 (1,1,1,0,0) | 19,14,2 | 12 | 2 | 0 |
| 3003 (2,1,1,1,0) | 93,68,20 | 49 | 18 | 1 |

The first channel therefore cannot obstruct. In the second channel there is at most one obstruction coordinate. Neither existence of a rational cohomology line nor a nonzero coefficient of the literal defect has been proved by this computation. The 7128 channel is separate.

The calculation uses signed orbit folding and the genuine Koszul deletion as proved for order two. For speed it computes rank A and rank A0, where A0 restricts A to columns *not* read by deletion. If the readable column count is t then rank[A;P]=t+rank A0, so deletion gains t+rank A0-rank A. All ranks below were computed modulo 65521. The rational Weyl multiplicity equals the folded constraint nullity in each case; the rank transfer argument in the second-jet proof applies.

    type  i  l  raw masks   folded   t      rank A  rank A0   nullity  gain
    165  11  3     65220     5874    714    5855     5153       19      12
    165  10  4      7540      738     24     724      702       14       2
    3003 11  3    104875    18424   3699   18331    14681       93      49
    3003 10  4     22150     4014    315    3946     3649       68      18

Reproduce with c++ -O2 -std=c++17 p05_117_cubic_sparse_rank_20261208.cpp -o /tmp/p05-cubic-rank, then python3 p05_117_cubic_two_types_20261208.py /tmp/p05-cubic-rank. For the rational character use the exterior-weight recursion from p05_117_origin_firstjet_characters_20261208.py through exterior degree eleven and call mult(l,14-l,mu) for l=3,4,5.
