# Published connection and flux join: exact result

In the contract's explicit bilinear convention map, all coefficients of
G4=B, C72=18B+9P and G2=6H agree with Appendix C.2 of Bossard, Kleinschmidt
and Sezgin, arXiv:1907.02080v3. https://arxiv.org/pdf/1907.02080v3

The producer checks 37,374,480 canonical connection-pair coordinates for
each of the two connection identities and 20,386,080 flux-pair coordinates.
All residuals vanish. The nonzero hatted, rank5 difference and flux control
counts are respectively 51040, 443520 and 63360. In particular the 443520
previously observed stationary-versus-hatted differences are precisely the
published rank5 bilinear, not an unexplained discrepancy.

The explicit gamma-word formulas are built separately from the earlier
parameter-derivative construction. Complete canonical-pair coverage proves
the quadratic Grassmann polynomial identities, since every such polynomial
has a unique expansion in these pairs. The flux sum includes all 24 signed
permutations and compares after clearing the denominator. All arithmetic
is exact and takes place on the GPU.

All four modes pass and have the same payload SHA-256:

    4a9fa094efb5c32fe68c345d78dfb254b58f2bd2a9f05c0ae028eda7c34365e4

Normal execution took 0.2830 seconds. The result joins the connection and
flux bilinears only. A full source action coefficient identification also
requires its Pauli tensor and normalization to be compared explicitly.
The unrestricted derivative three-gravitino Noether theorem is already
separately bound; remaining Noether sectors are not inferred from this
bilinear comparison, nor is any scalar-U irreducibility claim.
