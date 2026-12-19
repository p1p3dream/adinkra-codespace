# Exact physical256 and null Fock256 convention join

Four modes passed: normal, memcheck, synccheck, replay. Reports and
payloads agree exactly. Normal execution was0.73 seconds; memcheck17.42.

Seal: `755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014`.
Receipt: `results/constrained_construction_fock256_join_v1/sealed_report.json`.
All47 input/artifact hashes were independently verified after local sync.

-1048576 exact16-generator intertwining entries pass.
-131072 two-sided inverse entries pass.
-2359296 entries for all36 Spin(9) Lie generators pass.
-1048576 radical charge entries vanish.
-131072 physical metric/inverse entries pass.
-1136 sign-mutation entries are detected.

The join J is EVEN, with maximum Gaussian integer component48.
J^-1=N/192, where N has maximum component32. The independent physical
spinor embedding has ordinary norm1. No modular zero or numerical
rank estimate is promoted to characteristic zero.

The normalized physical charge-frame map is R2'=-R2(Gamma_v1-Gamma_w1),
with the canonical/anchor gamma sign bridge and reflected transverse z
explicitly retained. D12_a=Pi_phys sum_alpha R2'_(alpha,16+a) Q6_alpha.
The joined identity is D12_a J=12 J g_a. All scalar factors and the
physical versus Fock variance convention are in the frozen contract.

## Payload

`normal.json.bin`, magic FK256J01, followed by the producer's Stats,
then row-major arrays:

1. R2'[32,32], Gaussian signed64 pairs.
2. J[256,256], Gaussian signed64 pairs.
3. inverse numerator N[256,256], Gaussian signed64 pairs.
4. G2=2G[256,256], signed32.
5. I18=18G^-1[256,256], signed32.
6. LC[36,16,16], Gaussian signed64 pairs, equal to2L2 for the
   transported doubled-spinor Lie action.

The actual Stats ABI is bound by the producer source. Read it rather
than guessing offsets. The four-mode receipt binds the exact binary.

## Rejected evidence retained

The first two preflights found the missing canonical/anchor gamma sign
bridge. The third passed the frame but hit the integer overflow guard
because an unsigned gcd divisor changed signed division. The explicit
signed divider corrected that implementation error. Failed sources and
logs remain in the output family and are hash-bound. No sealed input was
overwritten; the corrected output-path alias guard rejects that possibility.

## Scope

This closes the physical/Fock convention prerequisite for scalar14
operator compression. It is not the operator block, image-lattice fiber,
physical socle, equation kernel, or irreducibility result. Covariant
trilinears still require raising the firsttwo indices before use as
vector-vector-covector tensors. The even join removes the odd-map
ambiguity but does not remove that variance obligation.
