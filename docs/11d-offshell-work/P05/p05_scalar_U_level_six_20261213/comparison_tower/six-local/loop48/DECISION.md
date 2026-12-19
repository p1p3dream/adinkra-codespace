# Both pending 48,47 supports fail the 3111 diagonal transfer

Only (48,47,44,43,32,8) and (48,47,44,43,42,32) in the saved ten_sum23 ledger are tested. Under the archived strict Spin(11)-equivariant free-deletion hypotheses, the first mixed jet forces x32=0 on both. This excludes each full support, not a boundary support with 32 removed, nor nonfree or homotopy formulations.

## The shared isotype and the signed deficit

Set J=3111 and let t=x48. The possible height-14 tops in both relevant layer rows are 4200, 4000, 2200, 2000 and 0. Their first four multiplicities are

    t, x47-t, x44-t, x43-x47-x44+t.

The singlet multiplicity can differ between the two cases. The minuscule rule gives one J in S tensor each of the four nontrivial tops and no J in S tensor the singlet. Consequently the J multiplicity in the common source P=S tensor top is p=x43, while its actual height-13 capacity is u=x43-x32. This uses the literal two layer rows and does not require a restriction to hook rays or absence of the lower tops.

## Positivity for every spectator, not just 4200

For each spectator T, let b_ij sum the squared norms over the nine letters of the block of gamma_a tensor I_T from channel j to channel i. A positive diagonal entry b_JJ means the compressed J vector intertwiner is nonzero. Exact Weyl characters give the list of channels and their possible edges; the two standard Clifford-Casimir moments are

    sum_j b_ij = 9 dim_i,
    sum_j (c_j - c_i)b_ij = 4(9+c_T-c_i)dim_i.

For 4200 the channels in order are 3111,3311,5111,5311. The possible non-diagonal edges are 01,02,13,23, and nonnegative a=b_23 is the only parameter. The moment equations give b_02=(7a-9216)/11 and b_01=16896/7-a. Thus a>=9216/7 and b_JJ=-32640/77+4a/11>=384/7, without assuming either edge at J itself is nonzero. The other three graphs are paths, so each edge is uniquely fixed by the partial divergence of the second moment. The J loop values are 8064/11 on 4000, 35200/63 on 2200 and 9856/9 on 2000. All bounds use ordinary Casimir and unscaled squared-norm conventions.

The exact Weyl calculation also gives multiplicity one for J in vector tensor J. Therefore, after common equivariant identifications of J in each spectator, the full gamma block is a single vector intertwiner on J tensored with a block-diagonal endomorphism of its multiplicity p-space. The block for each spectator is its own nonzero scalar times identity on the corresponding copies. Positivity does not identify the signs across the species, and no such identification is needed for invertibility. There is no contribution from the singlet or any coupling between distinct top spectators in gamma_a tensor I. This argument allows the actual forward and opposite kernels to mix the spectators arbitrarily.

## Mixed-jet contradiction

Let A and D be the forward and indexed-dual J kernel multiplicity spaces. At zero momentum the first maps satisfy YX=0, so their ranks sum to at most u and dim A + dim D >= 2p-u = p+x32. The differentiated mixed bracket pairs D to zero against the image of A under every compressed gamma component. By the unique J vector intertwiner and the invertible multiplicity block above, this means D annihilates the image of A under an invertible linear map. Thus dim A + dim D <= p, forcing x32=0. It would be insufficient to prove only the 4200 contribution and then apply that conclusion to mixed kernels; all four required positive blocks are included here.

audit.rs independently generates the minuscule lists and uses signed Racah-Speiser for the vector selection, derives the path norms and the square bound over the integers, and checks both signed deficit rows directly. No shared writes, archive sweep, remote jobs, physical reads or other supports were used.
