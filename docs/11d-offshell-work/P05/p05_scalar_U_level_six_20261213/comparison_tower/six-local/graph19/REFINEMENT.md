# Last 19 face: tight shared 175 forces genuine cross-spectator graphs

Scope: the single previously retained face for (45,44,28,27,19,18), with x19=x18=x45=x44=t>0. This is a five-coordinate first-image refinement and does not decide the support. No three-coordinate tensor-relation test is used.

## Exact new local condition on the 45 atop the five-face

Let A be the five-space and L=exterior^2 A the lowering letters. At height 27 the top is t copies of T=70 (trace-free Sym^2 A tensor A*) and t of T'=45 (trace-free exterior^2 A tensor A*), with common determinant twists understood. The relevant T' slots in L tensor T' are:

| index in the checker | dimension | weight at height 26 | status |
|---|---:|---|---|
| 0 | 210 | [8,8,4,4,2] | exclusive and tight |
| 1 | 175 | [8,6,6,4,2] | shared and tight |
| 2 | 15 | [6,6,6,4,4] | exclusive and tight |
| 3 | 40 | [8,6,4,4,4] | shared with surplus x28 |
| 4 | 10 | [6,6,6,6,2] | exclusive and tight |

The exact tensor model uses exterior monomials tensored with the dual vector; trace kernel coordinates are integral. It builds the cross-Casimir sum E_ij tensor E_ji, applies the scalar polynomials for its five distinct slot eigenvalues (2,0,-4,-3,-6), and checks each generated relation is an exact eigenvector. The rational first-jet rows are split by weight. Source: the same differentiated identities stated in FIVE-FACE, with p the wedge pairing into coefficient 0123.

For a single pure T' multiplicity line the top derivative rows rule out each of the three missing pairs {0,1}, {0,2}, {1,2}: in the same weight block with 17 skew columns, appending the required top functional gives exact rank increments 17->18, 12->13, 14->15 respectively. These are implications from the specified missing slots, without assuming other slots survive.

The parity-axis mixed derivative on L acts by a nonzero common scalar times identity. At exclusive tight slots 0 and 2, the forward and indexed-dual kernels are exact annihilators. The missing pair {0,2} is forbidden on both sides, so on either side those two kernels are complementary. If a nonzero pure T' line missed slot 1, its decomposition a+b in the two kernels has two nonzero components, by the other two pair cuts. On that two-line restriction impose only these relations: slot 0 on a, slot 2 on b, and slot 1 on a+b.

Use the first-image functional equation of FIVE-FACE: the unknown completely alternating term K(u,v,w) adds to p(v,w)f(u)-p(u,w)f(v), and the sum kills each of the specified relations in (w,top); also f itself kills these relations. The exact finite block in five_mix2_cert is at f weight [-1,0,0,2,2], 56 columns, 230 literal rows, rank 51. The checked integer row identity is -96 times the nonzero slot-0 target (copy b, tensor index 445) as a combination of 34 literal rows. All 56 columns are checked literally, not by modular rank. Thus every actual first-image functional vanishes on that target, even if additional relations hold. Since b lies in the slot-2 kernel, the missing pair {0,2} guarantees the slot-0 map on b is nonzero. This is a contradiction by equivariance. The proof applies in either direction, using the dual five-space for the indexed-dual side. Therefore each pure T' direction injects into the shared 175 on both sides.

## What this forces, and what it does not

At the shared 175 the domain multiplicity is E_T+E_T' of dimension 2t, and the next capacity is 2t. The parity-axis derivative again makes the two full kernels exact annihilators. Since each kernel has zero intersection with pure E_T', each has dimension at most t, hence exactly t. Taking the kernels as graphs over E_T, write the two graph matrices as K and L in dual coordinate frames. Orthogonality says K^t L=-I, so both are invertible. In particular neither side can lose any *pure* T direction at 175 either. There is genuine nonzero mixing, not a simultaneous absence or a separate direct sum on the shared target.

The pure 70 four-slot conclusion cannot be applied to this graph as though its shared channel vanished: a first relation identifies nonzero 175 outputs from inequivalent top spectators. An exploratory exact check of the graph with a pure T 450 relation, and the graph line in the first, second or diagonal exclusive T' kernel, found no top defect and did not force the tested T40 target to zero. This only scopes those restricted equations, not existence of the graph, and is not used as a proof input. The completed positive result here is the mandatory pure T' slot and the invertible graph condition.

An independent bounded length diagnostic also counted the saturated-first-coordinate sources at lengths 7,8,9 for 84,70,35 (multiplicities 6,27,13); none gives a source-absence proof. The literal prefix tests did not establish full coverage for the proposed two-letter route from 84 via 15 and 20. These diagnostics do not affect the preceding rank or prior four-face equality.

Files five_jet.rs/log and five_mix2_cert.rs/log are the reproducible exact positive receipts. The signed row identity in the latter is a standalone basis check. The earlier face registry is bound in inputs.sha256. No shared edits, prior scan replay, physical probes, or duplicate three-height work.
