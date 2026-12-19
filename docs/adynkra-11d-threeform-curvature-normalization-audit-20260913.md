# Three-form theta-five curvature normalization: bounded audit

## Scope and unchanged negative result

The typed-shorthand candidate from the expanded source has eleven four-form
terms. At lambda=(1,i) on coordinates (0,2), modulo 65521, the original
coefficients fail 266 of 330 selected closure rows. There are 259 nonzero
right sides. This remains a failed candidate, not a verified source identity.
The probe's `passed` flag means successful diagnostic execution, not closure;
`candidate_threeform_closure_verified` is explicitly false.

For ordered expanded-term indices 0 through 10, the curvature group is
{0,1,3,8,9,10} and the torsion group is {2,4,5,6,7}. The normalization is
1327104 U_candidate = sum_j coefficient_j Shape_j. The coefficient formulas,
slot-order conventions and actual samples are in the bound producer and
payload, rather than inferred from their names.

## Independent audit

Audit v3 independently contracts source terms 9, 8 and 3, using all 24
four-form permutations and all 120 theta permutations, explicit vector-index
sums, ordered gamma masks, and metric signs. It does not use the contraction
graph or its edge factorial. All 1980 query coefficients agree with the
original graph evaluation. Nonzero counts are 154, 300 and 12 respectively.
The 60-partition catalog and all 330 independently parallelized right sides
also agree. This does not independently verify the other eight terms.

The 330-by-11 closure-image matrix has rank 11; adjoining the right side
also has rank 11. Device back-substitution and a separate full residual pass
find zero residuals for the fitted coefficients. Relative to the original
coefficients their ratios are [4,4,1,4,1,1,1,1,4,4,4] modulo 65521.
This proves a unique fit on these rows, not a rational global identity.

Audit v1/v2 reported zero residuals but their executable acceptance predicate
did not explicitly require every diagnostic residual counter to vanish.
Their recorded counters are zero. Audit v3 strengthens the predicate to
require all catalog, contraction, right-side and fit residuals to vanish,
expected ranks and complete check counts. It supersedes their acceptance
predicate without rewriting the earlier producers or receipts.

Audit v3 payload:
0ddc6401adaee72e544d20beb8d34ae88ff78878bca1b40febf624246d0c64d7.
Four modes agree. Normal 0.221394s, replay 0.252211s. Arithmetic is on the GPU;
compilation, orchestration, serialization and hashes use the host.

## Held-out seed, without refitting

The separate holdout producer sets the second nonzero spinor coordinate to
3 and verifies all eleven pure-spinor quadrics and a nonzero two-form
bilinear. It does not solve for new coefficients. It evaluates both the
unchanged candidate and the pre-specified counterfactual multiplying only
the six curvature coefficients by four. Original: 263 failures out of 330;
counterfactual: zero failures out of 330, with 259 nonzero right sides.
All four modes agree. This is a second bounded diagnostic at the same prime,
not generic pure-spinor coverage, independent source-index verification of
all terms, or a proof that the publication must be amended.

## Source-level clue and remaining obligation

The recurrence for Omega at theta degree one in section 4.2 yields magnitude
1/2 multiplying theta R H. The ancillary `omegasvv1` uses magnitude 1/8.
The next h-spinor recurrence propagates this to magnitudes 1/24 versus the
ancillary `hss2` coefficient 1/96. This is a factor-four mismatch already
upstream of the vertex. Signs still require the precise index-order mapping.
This is our comparison of the written recursion with the ancillary notation,
not an author-confirmed correction. Preserve both formulas separately.
Sources: https://arxiv.org/abs/2305.19898 and its v1 source archive;
published version https://doi.org/10.1007/JHEP09(2023)018.
The archived source evidence is bound with this receipt.

Next obligations: derive the fully indexed recurrence comparison, construct
complete four-form comparison bases and an actual differential, and export
an exact rational gauge-plus-ideal witness if the candidate is globally valid.
No full published phase/coaction join, irreducibility or new interactions
have been established by this audit.
