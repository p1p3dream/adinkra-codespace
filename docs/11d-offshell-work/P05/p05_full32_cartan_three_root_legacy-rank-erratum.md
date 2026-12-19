# Retraction and exact re-audit

Retract the claim in `9d181157` and the associated handoff that the 24 legacy evaluations form a full chart. Their rank over the rationals is **22**. The genuine target still has dimension **24** and the separately selected genuine pivot panel has exact rank 24. No chart was rebuilt.

The shared rank helper divides without coercion. In `audit_chart_binding.py`, the legacy rank, the printed five/six ranks, and the minor-column selection were computed with plain integer lists and therefore used floating-point division. Treat those calls as uncertified. The saved six-minor itself was evaluated with exact fractions. The fresh rational re-audit verifies rank 5 for the archives, rank 6 after adjoining any one of the 19 remaining legacy evaluations, and the exact index-7 determinant 4897760256. It stores two independent exact relations among the legacy evaluations and two right-kernel vectors. The original receipt is preserved.

In `bind_chart_batched.py` and the original pricing script, the corresponding rank inputs are already fractions; the 68 separating-root rank came from `cl.exact_kernel`, which converts to fractions. The genuine 24-pivot independence is also verified by exact modular arithmetic and by the new rational audit. No other plain-integer uses of the shared rank helper were found in the positive-index scratch checkers.

For index 20, the original chart restriction was fraction-typed. Its independence from the five archives is now also certified by the exact integer six-minor -1224440064 on zero-based basis columns (0,1,2,3,4,9). The standalone physical certificate `cb7e3205` remains valid: exact target 1396376162213458083840, affine ranks 1/1 with all 38 reads nonzero, cumulative ranks 88/88, and 37 independent homogeneous vectors. The re-audit checked the saved exact restriction and all 88 substitutions, and verified independence by exact arithmetic modulo 65521. No physical contraction was replayed.

Exact audit and both kernels: `p05_full32_cartan_three_root_rational-rank-reaudit.json`, SHA-256 `f9c1ded26b683a8d2eeb4783a28aaf8e4fb8ecbffa2946080a17462b072093ca`.
