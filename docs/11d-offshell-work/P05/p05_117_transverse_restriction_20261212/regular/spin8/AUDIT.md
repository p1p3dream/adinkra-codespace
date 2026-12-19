# Finite rotation audit of Spin(8) wave minimality

Instead of the infinitesimal root, use the finite spin element with label matrix
(Γ4+Γ9)(Γ5+Γ10). The two vectors are orthogonal unit vectors by the literal Clifford tests. Their product preserves the radical labels, is a signed permutation squaring to minus identity there, and preserves the anticommutator metric.

audit.rs recovers its Fock implementer W from the unique transformed vacuum (mask 24) and successive transformed creators. It checks bijectivity, parity and all 4096 intertwiner equations, including zero actions, by integer arithmetic. Negating the vacuum coefficient alone breaks 16 equations. An overall phase is irrelevant for W A = A W. No Lie lift formula or pivot list from test.rs is used.

The audit reads the original signed final logs rather than the joined table. It verifies 2I as the exact integer sum of B5 through B8 and twice each of B0, B3, B9, B12, B14, B17, B20 and B21, on the stated chirality. The same vector kills every constraint modulo each prime; the exact reason for the low zeros is seed support. The 21 by 21 minor uses columns 0 through 20 and the ordered rows in audit.log. The three low keys are (0,107,65342), (0,61,65513), (0,61,65468); the other eighteen are finite rotation commutators. Determinants are 24441 modulo 65521 and 59165 modulo 65537. Replacing the final row by the preceding one gives zero. The first trial of pivot selection picked ten low rows, not three, because swaps moved them to the front of the search. Giving priority to original rotation-row indices produced the three-row certificate without any new evaluations.

This is a separate exact lower bound using the shared signed column definition and physical archive. Nonzero reduction suffices for the lower bound on the rational matrix; the upper bound needs no rank extrapolation. Run sh check.sh here for archive verification and the two small Rust checks only.
