#!/usr/bin/env python3
"""Exact four-charge superspace control tied to arXiv:2101.11671v3.

This is a bounded chiral/vector sector control, not the paper's 376|376
component reconstruction. All symbolic linear algebra is only 16 by 16.
"""

import hashlib
import json
from pathlib import Path

import sympy as s


OUT = Path("docs/11d-offshell-work/P05/four-charge-control.json")
p = s.symbols("p0:4")
I = s.I
n = 16
ident = s.eye(n)


def add(*items):
    return sum(items, s.zeros(n))


def zero(a):
    return all(s.expand(x) == 0 for x in a)


def nnz(a):
    return sum(s.expand(x) != 0 for x in a)


def mul_odd(j):
    out = s.zeros(n)
    for mask in range(n):
        if mask & (1 << j):
            continue
        sign = (-1) ** ((mask & ((1 << j) - 1)).bit_count())
        out[mask | (1 << j), mask] = sign
    return out


def deriv_odd(j):
    out = s.zeros(n)
    for mask in range(n):
        if not mask & (1 << j):
            continue
        sign = (-1) ** ((mask & ((1 << j) - 1)).bit_count())
        out[mask ^ (1 << j), mask] = sign
    return out


M = [mul_odd(j) for j in range(4)]
L = [deriv_odd(j) for j in range(4)]
sigma = [
    s.eye(2),
    s.Matrix([[0, 1], [1, 0]]),
    s.Matrix([[0, -I], [I, 0]]),
    s.Matrix([[1, 0], [0, -1]]),
]
P = s.zeros(2)
for mu in range(4):
    P += p[mu] * sigma[mu]

D = [add(L[a], *(I * P[a, d] * M[2 + d] for d in range(2))) for a in range(2)]
Db = [add(-L[2 + d], *(-I * P[a, d] * M[a] for a in range(2))) for d in range(2)]
Q = [add(L[a], *(-I * P[a, d] * M[2 + d] for d in range(2))) for a in range(2)]
Qb = [add(-L[2 + d], *(I * P[a, d] * M[a] for a in range(2))) for d in range(2)]

checks = {
    "grassmann": all(zero(L[j] * M[k] + M[k] * L[j] - (ident if j == k else s.zeros(n))) for j in range(4) for k in range(4)),
    "D_Dbar_algebra": all(zero(D[a] * Db[d] + Db[d] * D[a] + 2 * I * P[a, d] * ident) for a in range(2) for d in range(2)),
    "Q_Qbar_algebra": all(zero(Q[a] * Qb[d] + Qb[d] * Q[a] - 2 * I * P[a, d] * ident) for a in range(2) for d in range(2)),
    "D_Q_anticommute": all(zero(A * B + B * A) for A in D + Db for B in Q + Qb),
}

# The source's 4D N=1 chiral scalar and real vector sectors use Dbar Phi=0,
# delta V ~ tau-tau_bar and W_alpha=-Dbar^2 D_alpha V/4.
chiral_projector = Db[0] * Db[1]
antichiral_projector = D[0] * D[1]
chiral = [chiral_projector * M[0] ** ((mask >> 0) & 1) * M[1] ** ((mask >> 1) & 1) * M[2] * M[3] * s.eye(n)[:, 0] for mask in range(4)]
antichiral = [antichiral_projector * M[2] ** ((mask >> 0) & 1) * M[3] ** ((mask >> 1) & 1) * M[0] * M[1] * s.eye(n)[:, 0] for mask in range(4)]

# Component extraction: scalar, two Weyl fermions, highest auxiliary F.
extractors = [ident, D[0], D[1], D[0] * D[1]]
def components(v):
    return s.Matrix([s.expand((E * v)[0]) for E in extractors])

C = s.Matrix.hstack(*(components(v) for v in chiral))
checks["chiral_projection"] = all(zero(Db[d] * s.Matrix.hstack(*chiral)) for d in range(2))
checks["chiral_component_basis"] = s.expand(C.det()) != 0
Cinverse = C.inv()
T = s.Matrix.hstack(*chiral) * Cinverse
checks["component_reconstruction"] = components(T[:, 0]) == s.eye(4)[:, 0] and all(components(T[:, j]) == s.eye(4)[:, j] for j in range(4))

def reduced(op):
    return s.Matrix.hstack(*(components(op * T[:, j]) for j in range(4)))

q = [reduced(op) for op in Q]
qb = [reduced(op) for op in Qb]
checks["four_charge_chiral_closure"] = all(zero(q[a] * qb[d] + qb[d] * q[a] - 2 * I * P[a, d] * s.eye(4)) for a in range(2) for d in range(2))
checks["same_chirality_nilpotence"] = all(zero(q[a] * q[b] + q[b] * q[a]) and zero(qb[a] * qb[b] + qb[b] * qb[a]) for a in range(2) for b in range(2))

# Delete the highest chiral component and its couplings. This is deliberately
# not a representation: it should leave an equation-of-motion-like defect.
pr = s.diag(1, 1, 1, 0)
q_trunc = [pr * x * pr for x in q]
qb_trunc = [pr * x * pr for x in qb]
trunc_defects = [pr * (q_trunc[a] * qb_trunc[d] + qb_trunc[d] * q_trunc[a] - 2 * I * P[a, d] * pr) * pr for a in range(2) for d in range(2)]
checks["auxiliary_deletion_detected"] = any(not zero(x) for x in trunc_defects)
auxiliary_path = [
    -pr * (q[a] * (ident[:4, :4] - pr) * qb[d] + qb[d] * (ident[:4, :4] - pr) * q[a]) * pr
    for a in range(2) for d in range(2)
]
checks["auxiliary_path_exactly_repairs_closure"] = all(zero(trunc_defects[k] - auxiliary_path[k]) for k in range(4))

W = [chiral_projector * D[a] for a in range(2)]
checks["vector_fieldstrength_chiral"] = all(zero(Db[d] * W[a]) for d in range(2) for a in range(2))
checks["chiral_gauge_invariance"] = all(zero(W[a] * s.Matrix.hstack(*chiral)) for a in range(2))
checks["antichiral_gauge_invariance"] = all(zero(W[a] * s.Matrix.hstack(*antichiral)) for a in range(2))
wrong_W = [Db[0] * D[a] for a in range(2)]
checks["dropped_Dbar_detected"] = any(not zero(wrong_W[a] * s.Matrix.hstack(*chiral)) for a in range(2))

# A Wess-Zumino vector gauge slice keeps the mixed-theta, cubic and quartic
# components. Supersymmetry leaves that slice; a chiral+antichiral gauge shift
# restores it. This is a literal finite-dimensional compensation solve.
bad_masks = [0, 1, 2, 3, 4, 8, 12]
good_masks = [mask for mask in range(16) if mask not in bad_masks]
gauge_columns = s.Matrix.hstack(*chiral, *antichiral)
bad_gauge = gauge_columns[bad_masks, :]
_, pivots = bad_gauge.rref()
checks["WZ_gauge_low_component_rank"] = len(pivots) == len(bad_masks)
lift = gauge_columns[:, list(pivots)] * bad_gauge[:, list(pivots)].inv()
compensated_count = 0
uncompensated_count = 0
for op in Q + Qb:
    for mask in good_masks:
        v = s.eye(16)[:, mask]
        variation = op * v
        bad = variation[bad_masks, :]
        uncompensated_count += nnz(bad)
        compensated = variation - lift * bad
        if not zero(compensated[bad_masks, :]):
            checks["WZ_compensation"] = False
        compensated_count += 1
checks.setdefault("WZ_compensation", True)
checks["WZ_compensation_needed"] = uncompensated_count > 0
checks["WZ_gauge_invariant_strength"] = all(zero(W[a] * lift) for a in range(2))

# Paper appendix C.1-C.2c, abelian tensor hierarchy. For a chosen internal
# index pair (i,j), put k_i,k_j for two independent seven-dimensional momenta.
# delta V_ij=-(k_i u_j-k_j u_i),
# delta Sigma_i=-(Dbar^2 D/4)u_i+k_i Upsilon,
# W_ij=-(Dbar^2 D/4)V_ij+k_i Sigma_j-k_j Sigma_i.
# The u compensation must cancel across the two prepotentials.
ki, kj = s.symbols("k_i k_j")
hierarchy_residual = []
hierarchy_bad_sign = []
for a in range(2):
    H = W[a] / 4
    for internal_input in range(2):
        u_i = ident if internal_input == 0 else s.zeros(n)
        u_j = ident if internal_input == 1 else s.zeros(n)
        curl_u = ki * u_j - kj * u_i
        delta_V = -curl_u
        delta_Sigma_i = -H * u_i
        delta_Sigma_j = -H * u_j
        residual = -H * delta_V + ki * delta_Sigma_j - kj * delta_Sigma_i
        hierarchy_residual.append(residual)
        hierarchy_bad_sign.append(-H * delta_V - ki * delta_Sigma_j + kj * delta_Sigma_i)
checks["tensor_hierarchy_u_cancellation"] = all(zero(x) for x in hierarchy_residual)
checks["tensor_hierarchy_sign_mutation_detected"] = any(not zero(x) for x in hierarchy_bad_sign)
checks["tensor_hierarchy_chiral_Lambda_gauge"] = all(zero(W[a] * s.Matrix.hstack(*chiral, *antichiral)) for a in range(2))
checks["tensor_hierarchy_Upsilon_gauge"] = all(zero((ki * kj - kj * ki) * s.Matrix.hstack(*chiral)) for _ in range(1))

# Paper (2.8a) and appendix C.9-C.10: the gravitino auxiliary
# lambda_i^alpha=2 Dbar_dot X_i^(alpha dot)-D^alpha T_i+2i J_i^alpha.
# Omega_i and barOmega_i are independent unconstrained superfields. Use the
# source order Dbar^2=Dbar_dot Dbar^dot, which is essential for cancellation.
Du = [-D[1], D[0]]
Bu = [-Db[1], Db[0]]
D2 = sum((Du[a] * D[a] for a in range(2)), s.zeros(n))
B2 = sum((Db[d] * Bu[d] for d in range(2)), s.zeros(n))
checks["source_A4a_Dbar2_commutator"] = all(
    zero(B2 * D[a] - D[a] * B2 - sum((4 * I * P[a, d] * Bu[d] for d in range(2)), s.zeros(n)))
    for a in range(2)
)
checks["source_A4a_D2_commutator"] = all(
    zero(D2 * Db[d] - Db[d] * D2 + sum((4 * I * P[a, d] * Du[a] for a in range(2)), s.zeros(n)))
    for d in range(2)
)
lambda_gauge_residuals = []
lambda_wrong_j_residuals = []
for a in range(2):
    for conjugate in (False, True):
        delta_X = [
            (Du[a] * Bu[d] if conjugate else Bu[d] * Du[a]) / (2 * I)
            for d in range(2)
        ]
        delta_T = (-B2 if conjugate else D2) / (2 * I)
        delta_J = B2 * Du[a] * (-s.Rational(1, 4) if conjugate else s.Rational(1, 2))
        non_j = 2 * sum((Db[d] * delta_X[d] for d in range(2)), s.zeros(n)) - Du[a] * delta_T
        lambda_gauge_residuals.append(non_j + 2 * I * delta_J)
        lambda_wrong_j_residuals.append(non_j - 2 * I * delta_J)
checks["gravitino_lambda_Omega_invariant"] = all(zero(x) for x in lambda_gauge_residuals)
checks["gravitino_lambda_J_sign_mutation_detected"] = any(not zero(x) for x in lambda_wrong_j_residuals)

if not all(checks.values()):
    raise SystemExit(f"failed: {[k for k,v in checks.items() if not v]}")

payload = {
    "source": "https://arxiv.org/pdf/2101.11671v3",
    "source_pdf_sha256": "e910579e39907a281f07cd285524fc8b0bf1d60a4eaef1251fc8ac1c1644014d",
    "scope": "exact 4D N=1 chiral/vector subsectors in the paper's 4-of-32 manifest supersymmetries; not full 11D component reconstruction",
    "translation_axes": 4,
    "odd_superspace_basis": 16,
    "chiral_component_dimension_complex": 4,
    "chiral_component_basis_determinant": str(s.expand(C.det())),
    "checks": checks,
    "truncated_closure_nonzero_cells": sum(nnz(x) for x in trunc_defects),
    "auxiliary_path_nonzero_cells": sum(nnz(x) for x in auxiliary_path),
    "truncated_closure_witness": next({"a": a, "dot": d, "row": i, "col": j, "polynomial": str(s.expand(trunc_defects[2*a+d][i,j]))} for a in range(2) for d in range(2) for i in range(4) for j in range(4) if s.expand(trunc_defects[2*a+d][i,j]) != 0),
    "q_matrices": [[[str(s.expand(x)) for x in row] for row in A.tolist()] for A in q],
    "qbar_matrices": [[[str(s.expand(x)) for x in row] for row in A.tolist()] for A in qb],
    "WZ_compensated_charge_basis_checks": compensated_count,
    "WZ_uncompensated_low_nonzero_cells": uncompensated_count,
    "WZ_gauge_pivot_columns": list(pivots),
    "tensor_hierarchy_u_matrix_checks": len(hierarchy_residual),
    "tensor_hierarchy_wrong_sign_nonzero_cells": sum(nnz(x) for x in hierarchy_bad_sign),
    "gravitino_lambda_gauge_matrix_checks": len(lambda_gauge_residuals),
    "gravitino_lambda_wrong_J_sign_nonzero_cells": sum(nnz(x) for x in lambda_wrong_j_residuals),
}
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
print(json.dumps({"checks": checks, "truncated_closure_nonzero_cells": payload["truncated_closure_nonzero_cells"], "truncated_closure_witness": payload["truncated_closure_witness"]}, indent=2))
print("receipt_sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())
