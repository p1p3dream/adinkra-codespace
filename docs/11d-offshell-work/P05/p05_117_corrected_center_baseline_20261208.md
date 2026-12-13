# Corrected center baseline for standalone 117

The two frozen highest stencils remain nonzero after the center input is indexed by radical degree 4-r. At delta=1 the 210 straight/center pair is (10085,7396), and the 120 pair is (45980,52364). With c=41224, the respective (straight + c center)/2 and (straight - c center)/2 reads are 16788 and 23655 modulo 65521.

Opening both shared square rows on the native seed gives rows (44728,28380) and (4883,11598) in the two pole coordinates. Their determinant is 22962 modulo 65521. These numbers replace 2436, 1011 and 50821. The restricted four-direction exclusion stands; this does not test membership in the full 15-column space or establish irreducibility.

Verification: the frozen stencils were checked by SHA-256. The separate native check used the raw vacuum row and the nine diagonal square words at each pivot, without calling the corrected shared center evaluator. No isolated projector was rerun. Source receipt: e3c7099cac6ec08898e9479df34a3b633fc9b5d1800152c31c7f3f817402c5ab.
