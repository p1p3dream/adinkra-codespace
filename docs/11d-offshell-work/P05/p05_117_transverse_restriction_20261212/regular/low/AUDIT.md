# Independent low-count audit

The upstream witness-tests PACKAGE.sha256 is pinned in check.sh. The two evaluators share those inputs; this is an independent algebra and table audit, not an independent physical run. Parent evidence and the archived 93-file package are checked before extracting data.

- screen.rs partitions by occupation; low.rs checks the count histogram and modular rank. The key (r,u,m) has count r+16-popcount(m). There are 21 count-three and 110 count-five rows. The rank 11 of the 21 by 22 matrix at each prime is not used as a characteristic-zero upper bound.
- In clifford/full.rs the two bytes of an operator entry give output, then input. verify.rs constructs twice the ten projectors in order from the zero-based integer bank B:
  2B0, 2B14, B5+B7, 2B20, 2B9, 2B12, 2B3, 2B17, B6+B8, 2B21.
  It requires diagonal value 2, disjoint support, and exact coverage of even masks. It obtains the input groups independently from these matrices, checks each basis element has only one input group, and reads the first 22 columns from the earlier final logs. All 131 keys in each earlier log are distinct; the corresponding joined columns are checked entrywise.
- The first elimination uses unnormalized forward pivots. The verifier takes reverse pivot choices and modular inverses, including subsets with more than eleven columns up to the row limit. Exact mask lists agree in both implementations and at both primes. For each displayed minor the determinant is in the selected pivot-row order recorded in verify.log. The transpose calculation tracks permutation parity. Duplicating a row must destroy the minor.

| prime | mask 121 | mask 902 |
| --- | ---: | ---: |
| 65521 | 61442 | 45598 |
| 65537 | 22314 | 7255 |

Each minor uses eleven columns. Complementation is 1023 minus the mask, and counting the side below 512 counts each unordered pair once. See masks65521 for the shared positive exclusion list. The shell entry point is sh check.sh from this directory.

A second check of the length sign uses indices. Relative to the sum bases, the restricted equation has unit determinant. If i_E and i_S are the inclusions of the two sums, D i_E = i_S (D_121 direct sum D_902). Taking valuations gives 256 + length(ΔE) = length(ΔS), not the reverse. There is no inference that either inclusion separately has index zero.
