# Indexed location of the archived curvature normalization discrepancy

## Result and version boundary

For the bound arXiv:2305.19898v1 source archive, the curvature term of
`omegasvv1` is one quarter of the result required by the displayed indexed
connection recurrence. This is an internal comparison of those archived
formulas under their stated tensor definitions. It is not an author-confirmed
erratum or a review of every equation in the journal version.

The ambiguity from spinor-index placement has now been removed at this
order. The earlier leading-index audit resolved a sign issue; it did not
remove this factor. Physical field phases and the full source coaction
remain separate questions.

## Independently fixed curvature normalization

Write T_b(H) and R_bc(H) for the contractions of the paper's displayed
Tcal and Rcal tensors with an arbitrary four-form H. The new producer uses
the actual source gamma matrices and the right-most-index rules. It checks

    R_(alpha beta),bc
      + eta_cc [gamma^c_(gamma beta) T_(b alpha)^gamma
                  + gamma^c_(gamma alpha) T_(b beta)^gamma] = 0.

This is an independent torsion-to-curvature normalization check, not a fit
to the connection expansion. It passes on all 55*330*1024=18585600 entries.
Multiplying R by four or dividing it by four fails in 285120 entries.
Thus rescaling Rcal alone cannot reconcile the ancillary coefficient while
retaining the displayed torsion and Bianchi relation.

For a unit ordered four-form H_I, only two curvature cases survive. After
multiplication by six, the gamma-two term has coefficient two when both
b,c belong to I; the gamma-six term has coefficient eta_bb eta_cc when
neither belongs to I. Their wedge-order signs are retained. The torsion
contraction has gamma-three coefficient 1/6 and gamma-five coefficient
1/12. These follow by summing the ordered antisymmetric field indices,
not by assigning a different normalization to H.

## Spinor index and imaginary-unit bookkeeping

The source payload strips i from each one-form gamma. Rank two and rank
six therefore both acquire i^rank=-1 on restoration. Indexed lowering
uses O_alpha^delta C_(beta delta); ordinary ancillary multiplication uses
O C_lower. They differ by a sign. All 18585600 contracted entries verify
this distinction and the resulting symmetric lower-spinor curvature.
The source rank-three and rank-five torsion words restore respectively
-i and+i; the vector gamma supplies the additional i in the Bianchi check.

In the purely four-form sector, the bosonic connection at theta zero is
zero. The displayed recurrence then fixes the theta-one connection to
one half of theta contracted with R. In ordinary ancillary notation its
curvature coefficient is therefore -1/2, whereas `omegasvv1` records -1/8.
The separately expanded ancillary file gives exactly the same -1/8 tensor,
not a compensating redefinition of Rcal.

With a common denominator cleared, the producer compares 4*shape against
shape. The corresponding connection equation R-2 partial_(alpha Omega_beta)
vanishes for the recurrence tensor and fails for the literal ancillary
one in 285120 entries. There is no pure-spinor sampling or Fierz fit in
this calculation. Reversing the index rule is separately detected.

## Consequence and limits

The six-curvature-term factor-four diagnostic in the theta-five three-form
candidate has a concrete upstream source: this theta-one connection term.
The existing globally verified modified candidate remains explicitly
modified. This audit does not certify every higher ancillary term, export
all spinor-index ideal coefficients, determine physical field phases, or
establish a complete published superfield comparison.

No archived source or earlier receipt is edited. The v1 new producer was
a diagnostic with Bianchi counters; v2 makes zero Bianchi residuals, zero
spinor-symmetry residuals, agreement of the expanded ancillary contraction,
and detected literal connection failures mandatory. Both families pass
memcheck, synccheck, device and replay. Only the strengthened v2 predicate
supports the full stated result. Compilation initially needed the existing
header's cuBLAS link dependency; no scientific job ran in that failed build.

Sources and immutable inputs: archived main.tex, superfields.txt and
superfields_expanded.txt under results/published_threeform_source_evidence_v1;
source gamma payload and leading indexed audit. The arXiv landing page
currently lists v1: https://arxiv.org/abs/2305.19898 . The exact archive
hashes, producer hashes and validation receipts are bound by the seal.
