#!/usr/bin/env python3
"""Exact all-row rank of the six geometric grade18 calibration columns."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade18-geometric-stream-v1"
MANIFEST = BASE / "actual-image-curvature-fourform-grade18-regular-manifest.json"
CYCLIC = BASE / "actual-image-curvature-fourform-grade18-cyclic-payload-audit.json"
MUTANTS = BASE / "actual-image-curvature-fourform-grade18-geometric-mutants.json"
INDEPENDENT = BASE / "actual-image-curvature-fourform-grade18-geometric-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path: Path, expected_grade: int) -> list[dict[int, int]]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", blob, 8)
    assert cells == 1639960 and grade == expected_grade
    cursor = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, cursor)[0]
        cursor += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, cursor)
            cursor += 12
            assert value and cell not in values and cell < cells
            values[cell] = value
        channels.append(values)
    assert cursor == len(blob)
    return channels


def rref(rows: list[list[int]], width: int) -> tuple[list[int], list[list[Fraction]]]:
    matrix = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        value = matrix[rank][col]
        matrix[rank] = [x / value for x in matrix[rank]]
        for r in range(len(matrix)):
            if r != rank and matrix[r][col]:
                value = matrix[r][col]
                matrix[r] = [x - value * y for x, y in zip(matrix[r], matrix[rank])]
        pivots.append(col)
        rank += 1
        if rank == len(matrix):
            break
    return pivots, matrix


def primitive(vector: list[Fraction]) -> list[int]:
    denominator = math.lcm(*(x.denominator for x in vector))
    integers = [int(x * denominator) for x in vector]
    divisor = math.gcd(*integers)
    return [x // divisor for x in integers]


def nullspace(rows: list[list[int]], width: int) -> list[list[int]]:
    pivots, matrix = rref(rows, width)
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -matrix[row][free]
        basis.append(primitive(vector))
    return basis


def all_rows(columns: list[list[dict[int, int]]], operators: tuple[int, ...]):
    for operator in operators:
        for cell in sorted(set().union(*(column[operator] for column in columns))):
            yield operator, cell, [column[operator].get(cell, 0) for column in columns]


def exact_rank(columns: list[list[dict[int, int]]], operators: tuple[int, ...]):
    basis: list[tuple[int, list[Fraction]]] = []
    witnesses = []
    count = 0
    for operator, cell, original in all_rows(columns, operators):
        count += 1
        row = [Fraction(x) for x in original]
        for pivot, normalized in basis:
            value = row[pivot]
            if value:
                row = [x - value * y for x, y in zip(row, normalized)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            value = row[pivot]
            basis.append((pivot, [x / value for x in row]))
            witnesses.append({"operator": operator, "cell": cell, "row": original})
    return len(basis), witnesses, count


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and not manifest["complete_g18"]
    assert json.loads(CYCLIC.read_text())["manifest_sha256"] == sha(MANIFEST)
    assert json.loads(MUTANTS.read_text())["manifest_sha256"] == sha(MANIFEST)
    independent = json.loads(INDEPENDENT.read_text())
    assert independent["passed"] and independent["input_sha256"][str(MANIFEST.relative_to(ROOT))] == sha(MANIFEST)
    entries = manifest["available_geometric_columns"]
    assert len(entries) == 6
    columns = []
    modes = {}
    reports = {}
    for entry in entries:
        name, grade = entry["name"], entry["formal_degree"]
        primary = RUN / f"{name}.bin"
        report = json.loads((RUN / f"{name}.json").read_text())
        assert report["passed"] and report["source_grade"] == grade
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        columns.append(sparse(primary, grade))
        mode_hashes = {}
        for mode in ("replay", "memcheck", "synccheck"):
            binary = RUN / f"{name}-{mode}.bin"
            report_path = RUN / f"{name}-{mode}.json"
            assert sha(binary) == sha(primary)
            assert sha(report_path) == sha(RUN / f"{name}.json")
            if mode in ("memcheck", "synccheck"):
                assert (RUN / f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
            mode_hashes[mode] = sha(binary)
        mutant = RUN / f"{name}-mutation.bin"
        mutant_report = json.loads((RUN / f"{name}-mutation.json").read_text())
        assert mutant_report["passed"] and mutant_report["source_grade"] == grade
        assert sha(mutant) != sha(primary)
        modes[name] = {"primary_sha256": sha(primary), "four_mode_identity": mode_hashes,
                       "mutation_sha256": sha(mutant)}
        reports[name] = {"image_nonzero": report["image_nonzero"],
                         "membership_nonzero": report["membership_nonzero"],
                         "mutation_membership_nonzero": mutant_report["membership_nonzero"]}
    results = {}
    for branch, operator in (("plus", 1), ("minus", 2)):
        rank, witness, rows = exact_rank(columns, (operator, 3))
        kernel = nullspace([x["row"] for x in witness], 6)
        assert rank == 3 and len(kernel) == 3
        assert all(sum(row[i] * vector[i] for i in range(6)) == 0
                   for _, _, row in all_rows(columns, (operator, 3)) for vector in kernel)
        image_rank, image_witness, image_rows = exact_rank(columns, (operator, 3, 0))
        assert image_rank == 5
        results[branch] = {"constraint_rank": rank, "constraint_nullity": 3,
                           "constraint_witnesses": witness, "constraint_rows_checked": rows,
                           "integer_kernel_basis": kernel,
                           "constraint_plus_image_rank": image_rank,
                           "image_rank_on_constraint_kernel": image_rank - rank,
                           "image_witnesses": image_witness[rank:],
                           "constraint_plus_image_rows_checked": image_rows}
    assert results["plus"]["integer_kernel_basis"] == results["minus"]["integer_kernel_basis"]
    receipt = {
        "schema": "p06-grade18-geometric-stream-rank-v1", "passed": True,
        "complete_g18": False, "ordered_columns": [e["name"] for e in entries],
        "manifest_sha256": sha(MANIFEST), "cyclic_audit_sha256": sha(CYCLIC),
        "mutants_sha256": sha(MUTANTS), "independent_source_audit_sha256": sha(INDEPENDENT),
        "modes": modes, "reports": reports,
        "branches": results,
        "scope": "Exact all-row rank only on six geometric regular descendants at p=z longitudinal120. Two hook descendants are missing. No complete g18 C_sigma kernel, null selector, or universal inference.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-geometric-stream-rank.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
