#!/usr/bin/env python3
"""Replay the joint X5 minor using raw shards and a sparse block witness."""

import argparse
import hashlib
import json
from pathlib import Path
import struct


PRIMES = (1073741719, 1073741723, 1073741783)
READOUT = "365b01e6b2a207e18dac5aa53c7be5df014054cfdc6f235e39111d828bca2b42"
PLAN_ROWS = {"leading": 25344, "cubic": 109824}
# Replace columns 17 and 18 by their differences with columns 15 and 16.
# The chosen leading rows vanish on both differences, so the unavailable
# complementary cubic entries are in a block that cannot affect the minor.
DIFFERENCES = ((17, 15), (18, 16))
CUBIC_ROWS = (18336, 19680)
SCHEMA = "11d-physical-x5-joint-block-minor-v1"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read_json(path):
    return json.loads(path.read_bytes())


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def sub(a, b, p):
    return ((a[0] - b[0]) % p, (a[1] - b[1]) % p)


def mul(a, b, p):
    return ((a[0] * b[0] - a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p)


def determinant(matrix, p):
    # Eliminate over F_p[i], where x^2+1 is irreducible for these primes.
    matrix = [list(row) for row in matrix]
    det = (1, 0)
    for j in range(len(matrix)):
        row = next((i for i in range(j, len(matrix)) if matrix[i][j] != (0, 0)), None)
        if row is None:
            return (0, 0)
        if row != j:
            matrix[j], matrix[row] = matrix[row], matrix[j]
            det = sub((0, 0), det, p)
        a, b = matrix[j][j]
        det = mul(det, (a, b), p)
        norm_inv = pow((a * a + b * b) % p, -1, p)
        inv = (a * norm_inv % p, -b * norm_inv % p)
        for i in range(j + 1, len(matrix)):
            if matrix[i][j] == (0, 0):
                continue
            factor = mul(matrix[i][j], inv, p)
            for k in range(j + 1, len(matrix)):
                matrix[i][k] = sub(matrix[i][k], mul(factor, matrix[j][k], p), p)
    return det


def selection_columns(manifest, groups):
    require(manifest["groups"] == 44, "not the frozen group count")
    inventory = {}
    for job in manifest["jobs"]:
        g = job["group_index"]
        cols = tuple(job["global_ordinals"])
        require(inventory.setdefault(g, cols) == cols, "prime-dependent source ordering")
    require(sorted(inventory) == list(range(44)), "wrong groups")
    require([c for g in range(44) for c in inventory[g]] == list(range(77)),
            "frozen columns are not exactly 0 through 76")
    require(14 <= groups <= 44, "need cubic support groups and valid prefix")
    return {g: inventory[g] for g in range(groups)}


def read_input(entry, kind, ordinals):
    report_path = Path(entry["path"])
    report_data = report_path.read_bytes()
    report = json.loads(report_data)
    group = entry["group"]
    require(digest(report_data) == entry["report_sha256"], "report hash disagrees with selection")
    require(report["schema"] == f"11d-primal-physical-x5-highest-{kind}-pbw-sketch-shard-v1",
            "wrong shard source")
    require(report["event"] == f"{kind}_shard_published" and report["group"] == group,
            "unpublished or wrong group")
    rows = PLAN_ROWS[kind]
    require(report["rows_per_column"] == rows and
            report["row_layout"] == "prime-column-row-gaussian-u32-le", "unexpected binary shape")
    require(report["word_start"] == 0 and
            0 < report["word_end_exclusive"] == report["next_word"] == report["word_count_total"],
            "partial group")
    require(report["physical_x5_readout_sha256"] == READOUT and report["integer_plan_input_scale"] == 8,
            "unexpected covector or coefficient scale")
    require(tuple(report["ordinals"]) == ordinals and sorted(report["primes"]) == list(PRIMES),
            "column or prime disagreement")
    data = report_path.with_suffix(".rows").read_bytes()
    require(len(data) == 3 * len(ordinals) * rows * 8, "bad row file size")
    require(digest(data) == entry["rows_sha256"] == report["rows_sha256"], "row file hash mismatch")
    col = {}
    for i, prime in enumerate(report["primes"]):
        for j, ordinal in enumerate(ordinals):
            offset = (i * len(ordinals) + j) * rows * 8
            col[prime, ordinal] = data[offset:offset + rows * 8]
    return report, col


def packed_entry(column, row, p):
    pair = struct.unpack_from("<II", column, 8 * row)
    require(max(pair) < p, "matrix entry is outside the prime field")
    return pair


def sparse_matrix(matrix):
    return [[r, c, a, b] for r, row in enumerate(matrix) for c, (a, b) in enumerate(row) if a or b]


def restore(entries, n, p):
    matrix = [[(0, 0)] * n for _ in range(n)]
    for r, c, a, b in entries:
        require(0 <= r < n and 0 <= c < n and 0 <= min(a, b) <= max(a, b) < p,
                "invalid sparse matrix entry")
        require(matrix[r][c] == (0, 0) and (a or b), "duplicate or zero sparse entry")
        matrix[r][c] = (a, b)
    return matrix


def verify(receipt):
    require(receipt["schema"] == SCHEMA and receipt["covector_sha256"] == READOUT, "wrong receipt")
    n = receipt["columns"]
    groups = receipt["groups"]
    minor_columns = receipt.get("joint_minor_columns", list(range(n)))
    rank = len(minor_columns)
    require(20 <= n <= 77 and 14 <= groups <= 44, "invalid coverage")
    require(receipt["complete_77_columns"] == (n == 77 and groups == 44), "wrong coverage verdict")
    require(sorted(set(minor_columns)) == minor_columns
            and set(minor_columns) <= set(range(n))
            and {x for pair in DIFFERENCES for x in pair} <= set(minor_columns), "bad minor columns")
    require(receipt["changed_columns"] == [list(pair) for pair in DIFFERENCES], "wrong column operations")
    require(receipt["cubic_rows"] == list(CUBIC_ROWS), "wrong cubic rows")
    require(len(receipt["leading_rows"]) == len(set(receipt["leading_rows"])) == rank - 2
            and all(0 <= r < PLAN_ROWS["leading"] for r in receipt["leading_rows"]), "bad leading rows")
    require(tuple(field["prime"] for field in receipt["fields"]) == PRIMES, "wrong primes")
    for field in receipt["fields"]:
        p = field["prime"]
        leading = restore(field["leading_block"], rank - 2, p)
        cubic = restore(field["cubic_difference_block"], 2, p)
        d1, d2 = determinant(leading, p), determinant(cubic, p)
        # Moving the consecutive pair of difference columns to the end has even parity.
        d = mul(d1, d2, p)
        require(d != (0, 0) and list(d) == field["joint_det_mod_prime"] and
                list(d1) == field["leading_det_mod_prime"] and list(d2) == field["cubic_det_mod_prime"],
                "invalid joint determinant")
    return {"groups": groups, "columns": n, "joint_rank_lower_bound": rank,
            "complete_77_columns": n == 77, "joint_kernel_zero_proved": rank == n}


def certify(root, manifest_path):
    selection_path = root / "selection.json"
    selection = read_json(selection_path)
    groups = selection["contiguous_groups"]
    groups_to_cols = selection_columns(read_json(manifest_path), groups)
    require(selection["selected_groups"] == list(groups_to_cols), "not a contiguous selection")
    ordinals = [c for cols in groups_to_cols.values() for c in cols]
    columns, n = {}, len(ordinals)
    reports = {}
    chosen = {"leading": list(groups_to_cols), "cubic": [10, 11, 12, 13]}
    for kind in chosen:
        entries = {entry["group"]: entry for entry in selection[kind]}
        require(len(entries) == len(selection[kind]), "duplicate selected group")
        for g in chosen[kind]:
            report, parsed = read_input(entries[g], kind, groups_to_cols[g])
            reports[kind, g] = report
            columns[kind, g] = parsed
        require(len({reports[kind, g]["plan_sha256"] for g in chosen[kind]}) == 1,
                f"inconsistent {kind} integer plan")
    for g in chosen["cubic"]:
        for key in ("source_group_sha256", "source_pbw_plan_sha256", "source_sha256_by_lane",
                    "raw_terms_by_lane", "word_count_total"):
            require(reports["cubic", g][key] == reports["leading", g][key], "leading/cubic source mismatch")
    column_to_group = {c: g for g, cols in groups_to_cols.items() for c in cols}

    def column(kind, p, c):
        return columns[kind, column_to_group[c]][p, c]

    witnesses = root / "leading" / f"groups-0-{groups - 1}"
    leading_minor = read_json(witnesses / f"p{PRIMES[0]}-minor.json")
    keep, rows = leading_minor["columns"], leading_minor["minor_rows"]
    require(keep == sorted(set(keep)) and set(keep) <= set(ordinals)
            and all(a not in keep and b in keep for a,b in DIFFERENCES),
            "chosen leading pivot columns do not contain both difference anchors")
    require(len(rows) == len(set(rows)) == len(keep), "unexpected leading row selection")
    fields = []
    for p in PRIMES:
        require(p % 4 == 3, "not a Gaussian field prime")
        for a, b in DIFFERENCES:
            require(column("leading", p, a) == column("leading", p, b),
                    f"nonzero leading column difference modulo {p}")
        lead = [[packed_entry(column("leading", p, c), r, p) for c in keep] for r in rows]
        cube = [[sub(packed_entry(column("cubic", p, a), r, p),
                     packed_entry(column("cubic", p, b), r, p), p)
                 for a, b in DIFFERENCES] for r in CUBIC_ROWS]
        d1, d2 = determinant(lead, p), determinant(cube, p)
        fields.append({
            "prime": p, "leading_block": sparse_matrix(lead), "cubic_difference_block": sparse_matrix(cube),
            "leading_det_mod_prime": list(d1), "cubic_det_mod_prime": list(d2),
            "joint_det_mod_prime": list(mul(d1, d2, p)),
        })
    receipt = {
        "schema": SCHEMA, "groups": groups, "columns": n, "complete_77_columns": n == 77,
        "covector_sha256": READOUT, "selection_sha256": digest(selection_path.read_bytes()),
        "manifest_sha256": digest(manifest_path.read_bytes()),
        "leading_plan_sha256": reports["leading", 0]["plan_sha256"],
        "cubic_plan_sha256": reports["cubic", 10]["plan_sha256"],
        "leading_rows": rows, "cubic_rows": list(CUBIC_ROWS),
        "joint_minor_columns": sorted([*keep, *(a for a,_ in DIFFERENCES)]),
        "changed_columns": [list(pair) for pair in DIFFERENCES], "fields": fields,
    }
    verify(receipt)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    if (args.root is None) != (args.manifest is None):
        parser.error("provide both --root (selected shard run) and --manifest, or neither (verify receipt)")
    if args.root is not None:
        receipt = certify(args.root, args.manifest)
        with args.receipt.open("x") as file:
            file.write(json.dumps(receipt, indent=2) + "\n")
    else:
        receipt = read_json(args.receipt)
    print(json.dumps(verify(receipt), sort_keys=True))
