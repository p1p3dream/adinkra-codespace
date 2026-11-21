# A verified560 channel in the actual source row coaction

## Result

The matched two-form45 extraction row has a nonzero first supercharge
row descendant in a560-dimensional little-group tensor-spinor channel.
The statement concerns the unrestricted scalar source and the frozen
extraction, not survival under proposed source constraints or target closure.

At the physical momentum p=e10, in the recovered source-Q convention,

    r45 = u45/8279040,
    Q'_0 transpose u45 = theta0 wedge u45 +2i partial31 u45.

There is no complex conjugation in this transpose. The two pieces have

| theta degree | ambient weight dimension | nonzero coefficients |
| --- | ---: | ---: |
|13|161432|49767|
|11|65220|25935|

Their relative coefficient1:2i and common denominator8279040 are retained.
The maximum coefficient magnitude is784. No independent normalization of the
two pieces is performed. Before setting momentum to its representative, their
momentum degrees are3 and4, respectively; both have engineering degree19.

## Actual source Q and its transported normalization

The source convention is the one already fixed in the local-splitting proof:

    Q_a = partial_a -sum_b B_ab theta_b,
    B = C_physical Gamma_upper.p.

The saved exterior/Clifford bridge checks the left-derivative and ordered
creation signs. For state-coordinate exterior arrays, let A=exterior R,
with R=S inverse from the sealed Cartan-to-physical join. Direct substitution
and differentiation give

    A inverse Q_physical,a A
      =sum_i R_ai partial_i -sum_bj B_ab S_jb theta_j.

Combining physical charge indices with S produces

    Q'_i=sum_a S_ia A inverse Q_physical,a A
        =partial_i -sum_j B'_ij theta_j,
    B'=S B_physical(e10) S transpose.

The producer first builds B from the pinned physical C and Gamma10 arrays,
then checks all1024 Gaussian entries and symmetry. The result is

    B'=2i C_Cartan gamma_Cartan(z).

This factor is checked, not inferred merely from the prior gamma join or
replaced by1. Since B'_0,31=-2i, transposing the operator on the extraction row
gives precisely the displayed creation-plus-contraction formula. Applying Q'
to the coefficient vector instead would be a different operation.

The physical momentum remains spatial axis10. No real timelike momentum
rotation, hidden Fourier rephasing, or lower-spinor derivative identification
has been introduced.

## Independent coefficient and representation checks

Source-driven scatter constructs each piece. Target-driven gather reconstructs
all226652 output coordinates independently using ordinary exterior permutation
signs. Every coefficient agrees. The nonzero supports also provide49767 and
25935 detections of a zeroed-piece control, respectively.

Both pieces have doubled Cartan weight(3,3,1,1,1). All20 positive D5 roots
annihilate them. These tests use source scatter and an independent target
gather with explicit permutation inversion counting; all1733278 target
coordinate checks pass. The long-root convention is joined to the same
short-root spin representation as the sealed anchor.

Exact integer Weyl-dimension arithmetic gives560 for this highest weight.
Consequently the nonzero vector generates a560-dimensional irreducible
little-group channel in the row-state realization. The actual covector module
is its dual when rows rather than their column representatives are used.
The dimension and absence from a sum of plain spinor channels are unchanged.

The theta13 and theta11 entries are distinct homogeneous source coordinates.
Their nonzero values cannot cancel each other as an unrestricted source
functional. Together they specify ONE560 coaction channel with a fixed
relative coefficient; this gate does not count them as two independent560s.

## What follows and what remains open

The source row coaction is not confined to ordinary spinor channels. A target
whose fermionic representation contains no matching560 cannot reproduce this
unrestricted row coaction through an equivariant factorization. A constrained
source could still eliminate the descendant, and that would need an explicit
constraint or quotient check. This result does not exclude such a construction.

No complete55-row expansion was required. No physical-row completion, survival
after constraints, auxiliary supersymmetry join, full closure or irreducibility
is claimed. The opposite chirality and other descendants remain separate gates.

All scientific arithmetic executes on GPU. Compilation, orchestration, file
I/O, hashing and proof assembly execute on the host. The initial compilation
had a duplicate main caused by nested producer includes; changing the new
producer's include to the shared anchor resolved this before any scientific
run. Four-mode validation with identical payloads is required by the receipt.
