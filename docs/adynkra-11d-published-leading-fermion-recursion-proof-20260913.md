# Leading gravitino source: independent recurrence reduction

Version two retains every indexed-gamma and leading-bosonic check from the
preceding audit, and adds the fermionic theta^4 coefficient. It compares
three expressions in the free exterior algebra of v and w, keeping the
remaining theta-gamma-gravitino bilinears as independent formal symbols.
Thus it does not depend on Fierz identities or a favorable spinor sample.

The first path inserts the ancillary C_lambda,ab at theta degree two and
h_lambda^a at theta degree two into the displayed C_a,lambda,lambda and
C_lambda,lambda,lambda recurrences. The second starts from the separately
listed ancillary C_a,lambda,lambda at theta degree three. The third is
the displayed two-term theta^4 source formula. Multiplying by 35 clears
all denominators. Both paths give 7 times the first tensor shape minus
7 times the second, hence the displayed coefficients +1/5 and -1/5.

All 465850 formal coefficients agree: 366025 of the v^2 w times rank-one
spinor-bilinear type, and 99825 of the v^3 times rank-two type. An actual
wrong index placement in h_lambda^a is detected in 1980 coefficients.
Specifically its spinor bilinear is theta gamma^a Psi^b multiplied by v_b,
not theta gamma^b Psi^a. The older bosonic coefficient mutation is retained.

All four modes pass with identical payload SHA256:
3d1da3eb3f0238a5990eecf216280381ba7bbee3f544f14a2ccc57f3f9999b74.
Memcheck 0.472142s, synccheck 0.312402s, normal 0.226529s, replay 0.234258s.
The preceding 56320 matrix-index checks and 226875 bosonic formal slots
also remain zero-residual. Scientific arithmetic is GPU work; compilation,
IO and hashes remain host work.

This supplies another recurrence-to-displayed-source check, not a full
physical phase or compensated supersymmetry dictionary. It does not resolve
the separate higher-order three-form issue or prove irreducibility.
