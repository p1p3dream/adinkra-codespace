# P05: Joint zero correction on the high chiral blocks and \((3,3)\)

A single invariant Hermitian correction makes the \((2,4)\), \((4,2)\), and \((3,3)\) multiplicity blocks all **rank zero**, while keeping \((1,5)\) and \((5,1)\) zero. Thus \((3,3)\) clears all three caps \(7,6,5\), even under the stronger condition that the two chiral blocks remain identically zero. This is a pass on the specified blocks, not a realization of a full complement.

## Replay of the identical earlier correction

The checker first loads the literal 70 exterior-four coefficient matrices of the earlier common correction and applies them to every isotype of the original affine witness. It does not choose independent corrections for different blocks. The four expected zero blocks remain zero. In particular \((3,3)\) still has rank 20 and multiplicity inertia \((12,8,0)\) in that replay.

## Enlarged joint projection

The actual \((3,3)\) highest-weight chart has 20 copies, all in the exterior/Euler sector. In the factored chart its three contributions are \(t_-\otimes t_+\) with multiplicity two, \(v\otimes v\) with multiplicity 16, and \(t_+\otimes t_-\) with multiplicity two. Here \(t_+=(3,1)\), \(t_-=(1,3)\) and \(v=(2,2)\). There is no \((3,3)\) contribution in \(Q\otimes L\).

By the exterior-kernel argument, every invariant homogeneous correction relevant to these five blocks is a contraction of \(\Lambda^4 Q\) with the actual form bra and ket. All compatible charge and form multiplicity channels are included. The enlarged exact matrix has shape \(696\times664\) and rank **664**. The original 296-row projection retains rank 264; its two independent 16-entry spectator traces are unchanged. Thus the kernel of the original projection surjects onto all **400** \((3,3)\) cells. This also brings in the form-type cross channels absent from the original projection. Completeness follows from the full exterior-four parametrization, and the exhibited rank reaches the trace-constrained row ceiling.

One linear solve gives the negative of the replayed \((3,3)\) block and zero change on the old 296 cells. The checker reconstructs and Hermitian-symmetrizes the additional literal correction, verifies its 420 compact generator identities and all 696 projected cells, and adds it to the earlier literal correction. Alternation guarantees that both corrections preserve all polarization equations.

## Isotype signatures for the two single common corrections

The inertia entries are positive, negative, zero on each multiplicity space. The first two columns show the original common chiral correction, without retuning. The last two show the one extended correction.

| Isotype | Earlier rank | Earlier inertia | Extended rank | Extended inertia |
| --- | ---: | ---: | ---: | ---: |
| \((1,1)\) | 48 | \((26,22,0)\) | 48 | \((23,25,0)\) |
| \((1,3)\) | 35 | \((23,12,1)\) | 22 | \((14,8,14)\) |
| \((1,5)\) | 0 | \((0,0,2)\) | 0 | \((0,0,2)\) |
| \((2,2)\) | 68 | \((38,30,0)\) | 62 | \((37,25,6)\) |
| \((2,4)\) | 0 | \((0,0,12)\) | 0 | \((0,0,12)\) |
| \((3,1)\) | 35 | \((23,12,1)\) | 22 | \((14,8,14)\) |
| \((3,3)\) | 20 | \((12,8,0)\) | 0 | \((0,0,20)\) |
| \((4,2)\) | 0 | \((0,0,12)\) | 0 | \((0,0,12)\) |
| \((5,1)\) | 0 | \((0,0,2)\) | 0 | \((0,0,2)\) |

With irrep dimensions restored, rank falls from 710 to **428**, with extended inertia \((255,173,500)\). The displayed extended witness still exceeds all candidate rosters in \((1,1)\), both \((1,3)/(3,1)\) blocks, and \((2,2)\). This does not exclude other invariant Gram members or assert a lower bound on those four blocks. No tilt, global nonlinear fit, or roster change was performed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank33.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_rank33-20261202.json) · [Projected matrix and joint literal witness](p05_doublet_carrier_spin4_complement_rank33_matrix-20261202.json).
