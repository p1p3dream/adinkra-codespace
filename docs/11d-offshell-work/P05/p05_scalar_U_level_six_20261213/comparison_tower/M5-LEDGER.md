# Remaining embedded types: strict tower tests, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. What the counts measure

These are upper bounds on embedded maximal stabilizer tori, not
counts of full stabilizers, field lattices or successes. Use the
strong joint-subspace test over rational T and the exact algebraic
hypotheses in [DIRAC-WALL](DIRAC-WALL.md) A. B denotes the nonzero
transverse five-form, A its longitudinal coefficient and Z the
two-form. L numbers index [ten_m5flat.log](ten_m5flat.log), including
summary lines. No row is called solved merely because some of its
orbits are excluded. All counts retain both rank-four rows in the
general column and one in B only, subject to the old exclusions.

| Cumulative exclusion | Rank 2 | Rank 3 | Rank 4 | All | B only (2,3,4) | B total |
|---|---:|---:|---:|---:|---|---:|
| [M5-REVIEW](M5-REVIEW.md) input | 50 | 11 | 2 | 63 | 14,5,1 | 20 |
| Local pole, no possible root | 31 | 11 | 2 | 44 | 11,5,1 | 17 |
| Free A1 axis or torus | 15 | 10 | 2 | 27 | 8,5,1 | 14 |
| All possible roots free | 15 | 8 | 2 | 25 | 8,5,1 | 14 |
| Alternating highest string | 14 | 8 | 2 | 24 | 8,5,1 | 14 |
| Coincident doublets | 12 | 8 | 2 | 22 | 7,5,1 | 13 |
| First derivative pole | 11 | 8 | 2 | **21** | 7,5,1 | **13** |

### Whole rows removed

* Torus identity component forced by the root strings, then local
  pole: L16-23,25-27,29,31,32,40,43,44,47,50.
  [ten_m5ledger.log](ten_m5ledger.log) lists the running
  count after each of the 42 individual exclusions.
* Free single axis: L7,30,35,36,37,42,45,48,51,52,54,56,57,59,62,63,64.
  Multiple possible axes all free: L4,12. In either group use the
  torus test if there is no root.
* L24, L33/46 and L61: respectively the alternating-string,
  doublet and derivative tests, again with the torus test if
  there is no root. See [M5-ROOTS](M5-ROOTS.md).

### Rows still open

* Rank two: **28,34,38,39,41,49,53,55,58,60,65**. B only:
  28,34,39,41,58,60,65. Only 34,39,60 still allow torus identity
  component. L39 and L60 require it. For every other nonabelian
  case the derived rank is one; use the precise direction in
  [ten_m5axes.log](ten_m5axes.log). L53 and L55 require the
  residual A1 dimension to be a multiple of seven.
* Rank three: **5,6,8,9,10,11,13,14**. B only: 5,6,9,11,14.
  Only L5 still allows torus identity component and it requires
  it. L8 and L11 cannot have just the last-pair root. L8 with
  just the four-slot root requires residual dimension divisible
  by five. L14 needs a root in the triangle, not just a root
  on the repeated pair.
* Rank four: retain the non-toral, non-SU(5) alternatives from
  M5-POLES. For regular semisimple Z the full stabilizer lies in
  an ambient torus, so across all ranks **only L5,34,39,60**
  remain. This is an upper bound, not four examples.
* On L39 at full bracket rank [all fixed harmonic polynomiality
  tests pass](M5-L39.md). With direct visibility the second-order
  radial test and whole-box nonnegativity still reduce all twists
  to [eleven signed possibilities](M5-L39-TWIST.md). This does
  not remove the row and is not a field construction.

### Simultaneous tests on every retained row

[Whole boxes](M5-BOX.md) gives a necessary and sufficient
character test, including any lost measure on disconnected
components, not a construction of a field module. The
[M5-VERTEX](M5-VERTEX.md) directional intersection and scalar
endomorphism identities still apply on **every** row. In
particular **none** of the 13 B-only rows works for a model
finite over the local central coordinates. Nor can any row work
with that finiteness and simple A. A general row with this
finiteness would require a common component of dimension
45-dim H in all line limits. For example a torus identity
component needs dimension 43 at rank two or 42 at rank three;
one derived A1 costs another two dimensions of H, reducing
those requirements to 41 or 40. Without finiteness impose the
common limit inclusion, not the dimension bound. Impose also
[M5-PERIOD](M5-PERIOD.md) at nonzero null momentum. No remaining
row has a certified torsion-free visible realization carrying
the ordinary punctured wave and its first normal here.

## B. Reading the certificates

* [M5-LOCAL](M5-LOCAL.md) justifies the bounded smooth-test limit
  from polynomiality for **all fixed tensor tests**. The shared
  [integer core](ten_m5core.rs) uses the old rational row spans.
  For the component check it enumerates every independent selection
  including an odd weight, using the gcd of maximal minors for
  the saturation index. For S[N] it p-saturates the integral Lie
  basis (replace a row by a p-divided relation with coefficient
  between 1 and p-1, strictly lowering the index; stop at a
  p-unit). Thus all points of exact order N occur, up to overall
  inversion. All points of a selected profile have the same order.
  For each subset with nullity one and full-support dependence
  the reader records the circuit and whether its coefficients
  have one sign. Union of circuits checks no coloop. Union of
  positive circuits checks a strictly positive relation: sum the
  certificates, or conversely split a nonnegative kernel vector
  into extreme rays by intersecting with sum of coordinates one.
* [Local](ten_m5local.log) prints (N,l,q,r, profile count,
  positive minimum-rank count, witness) with counts modulo
  inversion. Tier 3 or 4 passes both p-unit checks; tier 4 in
  this file already has **no** root reflection even before the
  string test. Tier 2 needs extra component work. Tier 0 asserts
  no exclusion. Use [strings](ten_m5strings.log) to narrow the
  candidate roots. The label b1 is the B-only possibility, not
  whether a given orbit has other tensors.
* [Free axis](ten_m5freeaxis.log) uses the same tuple layout
  and permits zero residues off the matching planes only when
  movable. Tier 4 here means a single possible axis and both
  p-unit checks. Tier 3 is conditional on the displayed direction;
  tier 2 is used only with the qualifications in M5-ROOTS.
  [Residual](ten_m5residual.log) checks the noncentral profiles
  of B4 using reflections modulo p. These searches are witness
  searches, not converses. The residual reader's first draft had
  an unused untyped map, then an invalid divisibility assertion
  on integer representatives of torsion points. Neither attempt
  is used. The final reader requires the squared axis length to
  be a p-unit and divides in the residue field.
* [Ledger reader](ten_m5ledger.rs) joins the logs, checks the
  centre and coroot speed pairs, and verifies the simple-pole
  coefficient against 4225 Fourier monomials. The proof for
  arbitrary exponents is in M5-ROOTS B4.

## C. A/B/C and independent review

| A. Contract | B. Trace | C. Check |
|---|---|---|
| Rank 2 and 3 exclusions | M5-POLES B1, M5-LOCAL, M5-ROOTS | local, strings, axes, freeaxis, residual, ledger |
| L39 full bracket; twist filter also needs K=0 | M5-L39 and M5-L39-TWIST | l39, l39twist; all phases and finite prefix respectively |
| Whole boxes and directional limits | DIRAC-WALL B2-B3, M5-BOX, M5-VERTEX | Abel limit, old m5-window checks; conditional on central finiteness where stated |
| Two-form lift failure impossible; rational exchange passes full character test | CENTRAL-PHASE, PAIRED-ORBIT, [PAIR-BOXES](PAIR-BOXES.md) | pairboxes reconstructs both weight maps; not a lattice test |

Sol hand receipts: 01a275ef-0d88-72e3-82a2-7d2b36eb7ff1
flagged the nearby-lift problem, 01a275f2-0754-7292-8eb8-a14a5811fdfa
accepted the corrected B4 and the paired character argument;
01a275f5-cbb0-79c2-8470-de270c9e210b checked L14, L33/46 and L61;
01a275fb-4323-7202-863a-b40e399f53fa checked L39 and twist support.
These are hand checks, not independent executions of the readers.

Reproduce in this directory:

    set -e
    set -o pipefail
    shasum -a 256 -c m5-window.sha256
    shasum -a 256 -c torus117.sha256
    shasum -a 256 -c m5-local.sha256
    out=$(mktemp -d)
    for n in ten_m5{local,strings,axes,freeaxis,residual,ledger,l39,l39twist} ten_pairboxes; do
        rustc --edition 2021 -Awarnings -O -C overflow-checks=on "$n.rs" -o "$out/$n"
        "$out/$n" | cmp - "$n.log"
    done

## D. Appended direct-visibility track, 14 December

The 21-type table above still applies for a nonzero row and
arbitrary finite invisible K. The following **second track** uses
K=0 as in PAIR-TOWER A. [M5-PAIR-TOP](M5-PAIR-TOP.md) proves
the finite reduction before the integer enumeration. Neither
row is B-only. Each line below is cumulative.

| Exclusion under K=0 | Rank 2 | Rank 3 | Rank 4 | Total | B only | Finite K total |
|---|---:|---:|---:|---:|---:|---:|
| L53 pair-top and harmonic prefix | 10 | 8 | 2 | 20 | 13 | 21 |
| L55 pair-top and harmonic prefix | 9 | 8 | 2 | **19** | 13 | 21 |

Remaining rank two for K=0: 28,34,38,39,41,49,58,60,65.
The list is an upper bound. No exclusions here for the smaller
cardinal test. The previous ledger, script, log and manifest
are preserved in m5-before-sevens. Include ten_m5sevens before
ten_m5ledger in the reproduction instructions above.

| Further cut under K=0 | Rank 2 | Rank 3 | Rank 4 | Total | B only | Finite K total |
|---|---:|---:|---:|---:|---:|---:|
| L34 remove derived A1, retain toral | 9 | 8 | 2 | 19 | 13 | 21 |
| L39,60,34 connected torus prefix and wave rank | 9 | 8 | 2 | 19 | 13 | 21 |
| L34 connected repeated pole and extra column tests on all three connected tori | 9 | 8 | 2 | 19 | 13 | 21 |

See [M5-TOR-BORDER](M5-TOR-BORDER.md). Direct visibility now
**requires** torus identity component on all three; this does
not require a connected group. The strongest two-form condition
here is [PAIR-TRAIT](PAIR-TRAIT.md), not a whole-family exclusion.
Check m5-local.sha256 with the updated files and also check
m5-border.sha256. Additional readers in order: ten_m5a34,
ten_m5torprefix, ten_m5torcols. The columns reader consumes
the saved prefix; the ledger reader consumes the saved summaries.

### Reproducibility, appended track

* A: direct K=0, algebraic action, strong generic test over
  rational T. No new wave or first-normal construction.
* B: M5-ROOTS B1 and B4, M5-POLES B1, M5-BOX and the
  pair-top proof. PAIR-TRAIT B1 uses DIRAC-WALL B2, not a
  finite presentation. Sol receipt 01a2760f-7911-7f93-8ca2-e52d18169f08
  checked the local basis and finite-rank contradiction. Its
  conditional L34 weight example uses different planes; use
  the actual ten_m5axes coordinates in M5-TOR-BORDER, including
  both incomparable normals. No external review of the scans
  or PAIR-TRAIT D is assumed.
* C: in addition to the original readers, build and compare
  ten_m5sevens, ten_m5a34, ten_m5torprefix, ten_m5torcols and
  the updated ten_m5ledger with the flags above. One preliminary
  comparison piped the new ledger into head, causing a broken
  pipe. The full output was then captured and compared against
  the old prefix before appending. The predecessor manifest
  SHA256 is 24575ecfda85dad2adbe59f6d781c95973da21e81217c6da69e744c844b6d17f.
