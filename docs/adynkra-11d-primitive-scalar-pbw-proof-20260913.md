# Complete non-null primitive scalar Clifford matrix

## Representation and PBW map

At canonical p=e0 the symmetric Clifford pairing is C Gamma0. Its only
nonzero entries pair a with31-a. Put m_a=-c_a chi_a, where
c_a=(-1)^popcount(a&21), chi_a=(-1)^popcount(a). On the16-oscillator Fock
space take D_a=2m_a annihilation_a and D_(31-a)=creation_a.
All67108864 generator-pair/state anticommutators are checked exactly.

To quantize an exterior mask, reorder its selected indices into ascending
oscillator order, with a before31-a within a pair. For a complementary
pair use (D_a D_b-D_b D_a)/2=m_a(1-2N_a). Distinct oscillator pairs have no
Clifford contractions between them. Their antisymmetrized product therefore
factors into those pair operators and remaining single generators, with
the recorded reordering sign. This proves the paired PBW formula; it is
not the uncorrected ordered derivative product.

Every compatible symbol/state contribution is independently evaluated in
two ways: a closed occupation-parity formula and sequential Fock action.
The reordering signs are independently computed by a bit formula and an
explicit inversion count. Their complete accumulated integer matrices
also agree. The number of contributions is1683963102.

The maximum possible absolute accumulated coefficient is bounded by
807980*3960*65536, well below signed64-bit capacity. The maximum observed
absolute matrix entry is1013760. There is no floating-point rank step.

## Complete blocks and rank scope

All65536 states are sorted by Cartan weights. The zero-weight scalar
preserves these weights, verified for every emitted contribution. There
are5817 blocks, maximum dimension222, with3140062 total matrix cells.
Exactly747372 entries are nonzero. The complete integer matrix, ordering,
block metadata and block ranks are exported, not just an aggregate receipt.

GPU Gaussian elimination over the prime field with65521 elements gives
total rank23276. This proves characteristic-zero rank at least23276.
It does not prove rank exactly23276, non-null invertibility, an exact
kernel dimension, or a local superfield reduction. A rank drop in finite
characteristic is still possible until an integer upper bound is supplied.

## Validation and preserved failure

The initial v1 run passed memory checks but failed synchronization checks
inside the block-rank kernel. On a missing pivot, one thread could update
the shared pivot for the next column before all threads had read the old
branch condition. That run is preserved and not used as a certificate.

The v2 kernel snapshots the pivot and synchronizes before branching. All
four validation modes pass with identical integer payloads. Normal execution
took0.316 seconds. The payload SHA256 is
8b21d63ce1dc31604a6c96f4344e43d22e9ed257fbefa1e383e4d424886a24d5.
The validated producer is cuda/primitive_scalar_pbw_v2.cu.

The runner's earlier prerequisite-transfer and wrong-output-directory
failures occurred before GPU stages. Existing-output guards prevented any
overwrite of the primitive-scalar construction. Their logs remain preserved.

## Next finite question

Determine an exact characteristic-zero rank upper bound. Nonzero row/column
counts may suffice. If not, test exact matrix identities before undertaking
a large rational kernel reconstruction. Any rational projector obtained at
non-null momentum must retain its localization and momentum-denominator
scope. It is not automatically a local off-shell projector or irreducibility
certificate.
