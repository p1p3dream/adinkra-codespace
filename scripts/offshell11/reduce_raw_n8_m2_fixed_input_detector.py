"""Exact three-coordinate detector for further N=8 products at input 1:1."""
import hashlib
import json
from pathlib import Path

from sympy import Matrix, Rational, eye

DOCS = Path(__file__).resolve().parents[2] / "docs"
PREFIX = "scalar-superfield-pure-spinor-raw-n8-"


def read(name, digest):
    data = (DOCS / (PREFIX + name + "-20261201.json")).read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    return json.loads(data)


def mat(rows):
    return Matrix([[Rational(n) for n in row] for row in rows])


def main():
    old = read("m2-first-join", "f741d32c4264c63813604b9248849cdc20f0c0af1d865d679e43e6573737fe20")
    hit = read("m2-channel-screen", "665c4756cbe34b57af4246360c55eadcc0d65d462734031f6f388b6fca394ece")
    im = read("actual-image", "8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad")
    assert im["probes"] == old["probes3"]
    def joined(group, extra, triangle):
        return mat([[*r[0], e[0], t[0], *r[1], e[1], t[1]]
                    for r, e, t in zip(old[group], old[extra], triangle)])
    L = joined("upper_two_products_Y3", "m2_two_products", hit["checked"][0]["field_products"])
    C = joined("upper_two_products_d3", "m2_two_closure_columns", hit["relaxed_hit"]["closure_products"])
    D = mat([r[:-1] for r in im["exact_image_and_field_rows"]])
    B = D.row_join(L[:, :15] + L[:, 15:])
    Z = Matrix.zeros(C.rows, D.cols).row_join(C[:, :15] + C[:, 15:])
    x = Matrix(hit["relaxed_hit"]["nonexact_witness"]["coefficients"])
    y = L * x
    assert (C * x).is_zero_matrix and x.reshape(2, 15).rank() == 2
    assert D.rank() == 12 and D.row_join(y).rank() == 13
    piv = B.rref()[1]
    assert len(piv) == 23 and Z.rank() == 11 and B.col_join(Z).rank() == 23
    basis = B[:, list(piv)].row_join(y)
    differential = Z[:, list(piv)].row_join(Matrix.zeros(C.rows, 1))
    assert basis.rank() == 24
    added = basis.row_join(L).rref()[1][24:]
    assert len(added) == 2
    cols = [j - 24 for j in added]
    basis = basis.row_join(L[:, cols])
    differential = differential.row_join(C[:, cols])
    rows = list(basis.T.rref()[1])
    assert len(rows) == 26
    inv = basis[rows, :].inv()
    field = D.row_join(L)
    all_coords = inv * field[rows, :]
    assert basis * all_coords == field
    assert differential * all_coords == Matrix.zeros(C.rows, D.cols).row_join(C)
    assert differential[:, :24].rank() == 11 and differential.rank() == 13
    detector = inv[23:, :]
    assert (detector * B[rows, :]).is_zero_matrix
    assert detector * y[rows, :] == eye(3)[:, 0]
    print(json.dumps(dict(
        schema="raw-n8-fixed-input-residual-detector-v1", fixed_input=[1, 1],
        field_receipt_order="probes3 of m2-first-join", zero_based_field_rows=rows,
        detector_rows=[[str(v) for v in detector.row(i)] for i in range(3)],
        old_field_rank=23, old_closure_rank=11, total_field_rank=26, total_closure_rank=13,
        paired_witness_residual=[1, 0, 0], final_two_paired_basis_columns=cols,
        test="For further certified fields on the same common input, their residual span must contain (1,0,0). Closure can then be restored using the old columns at that same input.",
    ), indent=2))


if __name__ == "__main__":
    main()
