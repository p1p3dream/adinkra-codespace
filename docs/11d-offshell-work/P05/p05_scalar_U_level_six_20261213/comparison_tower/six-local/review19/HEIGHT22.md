# Hand review of the new height-22 steps for the last 19 support

**Verdict:** the stated height-22 inferences pass, with the scope below. This is a read-only mathematical review of the implications and their signed conventions against the existing source and receipts. No integer elimination was run. The four/five-height ordered-path contradiction was not re-audited here.

## Dual symmetric and mixed hook

Use the extended FOUR-BRIDGE orientation as an input, not as a consequence of the three-height length test. Its symmetric channel is tight in both Spin(5) summands and can be read independently of the added exterior-square top. On the indexed dual it kills the whole Sym^3 A channel.

For independent a,b, X(a,u)(a^2 v)=0 on the dual. Polarize the same-half bracket, differentiate it in the a wedge b direction, and use that the returning derivative vanishes on the top. Only the return acting on X(b,s)(a^2 v) remains. Its output is a common nonzero scalar times Omega(u,s) a^2 v. Since Omega is nondegenerate this is injective in s tensor v (and on symmetric multiplicities). The input b tensor a^2 has nonzero hook projection after its symmetric-cube projection is killed. Restricting to the 16 in S tensor V therefore rules out a pure symmetric multiplicity vector in the hook-16 kernel.

For a mixed kernel line, the two SL(3) hook embeddings can be taken as the cyclic trace-free tensors

    2[a|bc] - [b|ca] - [c|ab],
    [b|c^a] - [c|a^b].

The latter is symmetric under swapping b and c by exterior signs, and its cyclic sum cancels termwise. The nonzero relative scalar is absorbed in the chosen alternating multiplicity basis. In ten_mixed_relation the lower triangular convention u>v for the alternating three-label symbol has sign minus when the third label a is outside (v,u), plus when v<a<u. Its p(u,v) is symmetric since both the A-wedge and Omega are skew. The inhomogeneous alternating-row convention differs from the convention in SIX-PLANE at most by reversing the unrestricted alternating unknown with the row equation; it has no relative sign defect. The reported killed coordinate X(0) Sym 1 v02 is X(0,s0)(01 v02), with v02 primitive because Omega_02=0. The symmetric-cube relation on (0,0,1) reads

    2 X(0,s0)(01 v02) + X(1,s0)(00 v02) = 0.

The second term is nonzero by the preceding injection. This rules out the mixed line; I also checked the stated independent two-axis receipt is the one with the mixed relation retained, not a weaker negative control.

## Pure alternating hook and the word-length bound

For a pure alternating line, identify A tensor Alt^2 A with End(A) tensor det A. The alternating hook is the traceless part: off-diagonal entries and diagonal differences. The exterior-index sign on the missing A-axis is essential. In the exterior-blade convention the differences [b|c^a]-[c|a^b] have canceling trace, and the separate missing-axis code uses signed diagonal differences. Both consistently impose only this hook on the 16. The wedge recursion in ten_alt_length uses all 12 letters and the exact span from the preceding degree. Its dimension counts are 990-927=63, 3300-3276=24, and 7425-7425=0 (15 times the applicable binomial of 12). I disregard the optional last-two-weight display of that file as instructed.

In the separate slice, the assigned spin weights are (1,1),(-1,-1),(1,-1),(-1,1), with opposite symplectic pairs 01 and 23. The primitive pairs 02,03,12,13,01-23 have exactly the five displayed weights (2,0),(0,2),(0,-2),(-2,0),(0,0). The contraction relations are homogeneous in those weights, so the pivot counts by last weight in the 955 slice are legitimate. Its four weights require a Spin(5) spinor constituent of dimension at least four. Any SL(3) highest weight dominating 955 at central coordinate sum 19 has dimension at least six; a higher one has dimension strictly greater than six. For example the other dimension-six module has doubled Dynkin differences (0,4), incompatible with integral coordinates summing to 19, and dimensions three and one cannot dominate 955. Thus the 955 spinor accounts for all 24 dimensions, with no additional 775 constituent. The 775 slice is another weight in the same representation.

From the indexed top at height 22, opposite letters can be moved to act first and vanish on the top. Move the remaining letters past each other to apply the imposed +1 ideal on that pure line before any +3 letters. Degree four in +1 is then zero; there are at most three +1 and four +3 letters. The entire quotient's indexed-dual head is a Spin(11)-equivariant submodule of the dual of the ordinary head: it has weights with each coordinate at most three and all odd. Consequently three-coordinate height <=9 and odd is necessary at any possible read on that head. Fewer than four +3 letters leaves height >=10. Four +3 letters consume the full four-spinor exterior volume (Spin(5)-trivial) and subtract (4,4,4), leaving only k=1 or k=3 +1 by parity. At k=3 the 955 constituent becomes 511, which cannot occur in the head. At k=1 the only possible first-three target is 333 arising from 777 (the other hook begins 975); the tail is 4 or 16 in S tensor V. At 333 the head is a subquotient of Sym^3 of the top spinor 4, the irreducible 20; neither 4 nor 16 occurs. Thus a pure alternating hook kernel line would have no nonzero word read on the head, contrary to generation by its lift. This use of the length-three result needs only the homogeneous dimension and one slice, not the inconsistent weight diagnostic.

## Forward consequences

With no pure symmetric, mixed, or pure alternating dual hook-16 line, the dual map is injective on its full multiplicity space; the exact tight capacity makes it onto this first-layer isotype. The zero mixed product then kills the whole original hook-16 output.

For the alternating cube, the tight argument uses both Spin(5) summands 4 and 16 together, not a single isolated loop. Transverse gamma acts on S in S tensor V. On the whole cube, equality of ranks and the mixed derivative show a first kernel is invariant under even Clifford products on S. Since these generate End(S), Spin(5) covariance and irreducibility of V give a kernel of the form S tensor V tensor a multiplicity subspace. A nonzero line in that subspace misses the whole alternating cube and also the forward alternating hook-16. That is mask 001010 in ten_tangent19 (bits 1 and 3). On the fixed top the differentiated top equation must realize every top functional; the 10 additional pure top-coordinate pivots contradict this. The independent integer receipt also isolates the blocked coordinates 30 through 39. One genuine top-coordinate contradiction is enough. Thus the full forward alternating cube injects.

These conclusions concern the marked height-22 spaces and their indexed dual with the stated head and strict differentiated brackets. No conclusion is drawn here about the later four-coordinate arrow order, the shared 175 proof (already sealed separately), or a general action.
