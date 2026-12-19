#!/usr/bin/env python3
"""Exact independent join and left-separator audit of theta10 necessary map."""
from __future__ import annotations

import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta10_coupled_necessary_rank.json"
TARGET = BASE / "theta9_target_all372_independent_audit.json"
PRE = BASE / "theta10_lift_preflight.json"
OUT = BASE / "theta10_coupled_separator_independent_audit.json"
SECTORS = ((3, "128"), (3, "16"), (4, "128"), (4, "16"), (5, "128"), (5, "16"))
BLOCKS = tuple((k, branch) for k in (3, 4, 5, 6)
               for branch in ("126", "84p", "84n", "36"))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def target_path(j: int, label: str) -> Path:
    name = "theta9_pair_j3_128.json" if (j, label) == (3, "128") else f"theta9_pair_j{j}_{label}_sector_v2.json"
    return BASE / name


def modular_rank(columns: list[dict[int, Fraction]], prime: int) -> int:
    pivots: dict[int, dict[int, int]] = {}
    for column in columns:
        residual = {row: value.numerator*pow(value.denominator, -1, prime)%prime
                    for row, value in column.items() if value.numerator%prime}
        residual = {row: value for row, value in residual.items() if value}
        while residual:
            lead = min(residual)
            old = pivots.get(lead)
            if old is None:
                inverse = pow(residual[lead], -1, prime)
                pivots[lead] = {row: value*inverse%prime for row, value in residual.items()}
                break
            factor = residual[lead]
            for row, value in old.items():
                next_value = (residual.get(row, 0)-factor*value)%prime
                if next_value:
                    residual[row] = next_value
                else:
                    residual.pop(row, None)
    return len(pivots)


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    target = json.loads(TARGET.read_text())
    pre = json.loads(PRE.read_text())
    assert primary["passed"] and target["passed"] and pre["passed"]
    assert target["complete_j3_to_j5_invariant_target_dimension"] == 372
    assert primary["source_channels"] == 444 and primary["real_imag_rows"] == 744
    matrix_path = ROOT / primary["matrix_payload"]
    assert sha(matrix_path) == primary["matrix_payload_sha256"]
    with gzip.open(matrix_path, "rt") as handle:
        payload = json.load(handle)
    assert len(payload["columns"]) == 444 and len(payload["defect"]) == 744
    sector_widths = {(row["j"], row["type"]): 2*row["invariant_target_singlets"]
                     for row in target["sectors"]}
    offsets = {}
    offset = 0
    for sector in SECTORS:
        offsets[sector] = offset
        offset += sector_widths[sector]
    assert offset == 744
    assert all(payload["sector_real_imag_slices"][f"j{j}_{label}"] ==
               [offsets[j, label], offsets[j, label]+sector_widths[j, label]]
               for j, label in SECTORS)
    defect = []
    for sector in SECTORS:
        pair = json.loads(target_path(*sector).read_text())
        assert pair["passed"]
        defect.extend(Fraction(value) for complex_pair in pair["projected_momentum_values"]
                      for value in complex_pair)
    assert len(defect) == 744
    assert [[value.numerator, value.denominator] for value in defect] == payload["defect"]
    separator = {row: Fraction(num, den) for row, num, den in
                 primary["first_nonmembership_residual"]["left_separator"]}
    assert len(separator) == 138 and all(row % 2 == 0 for row in separator)
    assert primary["first_nonmembership_residual"]["row"] == 698
    assert max(separator) == 698
    columns = []
    labels = []
    sources = []
    for k, branch in BLOCKS:
        external = "84" if branch.startswith("84") else branch
        expected = pre["theta10_source_by_radical_degree"][k][external]
        sector_data = {}
        source_files = set()
        for j, label in SECTORS:
            if j not in (k-1, k):
                continue
            path = BASE / f"theta10_adjoint_k{k}_{branch}_j{j}_{label}.json"
            report = json.loads(path.read_text())
            assert report["passed"] and report["copies"] == list(range(expected))
            assert report["bindings"][str(target_path(j, label).relative_to(ROOT))] == sha(target_path(j, label))
            source_files.update(name for name in report["bindings"] if "theta10_source_highest_" in name)
            sector_data[j, label] = report
            sources.append(path)
        assert len(source_files) == 1
        source_path = ROOT / next(iter(source_files))
        source_report = json.loads(source_path.read_text())
        assert source_report["passed"]
        sources.append(source_path)
        for copy in range(expected):
            column = {}
            for j, label in SECTORS:
                if (j, label) not in sector_data:
                    continue
                pairs = sector_data[j, label]["projected_d0_values_rational_pairs"][copy]
                assert len(pairs)*2 == sector_widths[j, label]
                base = offsets[j, label]
                for local, complex_pair in enumerate(pairs):
                    for part, number in enumerate(complex_pair):
                        value = Fraction(*number)
                        if value:
                            column[base+2*local+part] = value
            assert all(row%2 == 0 for row in column)
            saved = {row: Fraction(num, den) for row, num, den in payload["columns"][len(columns)]}
            assert column == saved
            assert [k, branch, copy] == payload["source_labels"][len(columns)]
            columns.append(column)
            labels.append([k, branch, copy])
        print(k, branch, expected, flush=True)
    assert len(columns) == len(labels) == 444
    responses = [sum(separator.get(row, 0)*value for row, value in column.items())
                 for column in columns]
    assert all(value == 0 for value in responses)
    defect_response = sum(separator.get(row, 0)*value for row, value in enumerate(defect))
    expected_response = Fraction(*primary["first_nonmembership_residual"]["value"])
    assert defect_response == expected_response and defect_response != 0
    ranks = {str(prime): modular_rank(columns, prime) for prime in (65521, 65537, 65539)}
    assert ranks == {"65521": 360, "65537": 360, "65539": 360}
    mutation_row = min(separator)
    mutation_delta = separator[mutation_row]
    assert mutation_delta != 0
    receipt = {
        "schema": "direct-splitting-fourform330-theta10-coupled-separator-independent-audit-v1",
        "passed": True,
        "source_columns_rebuilt_from_adjoint_receipts": 444,
        "target_real_imag_rows_rebuilt_from_physical_pair_receipts": 744,
        "all_sparse_matrix_columns_exact_equal_payload": True,
        "left_separator_support": len(separator),
        "all_444_exact_separator_source_responses_zero": True,
        "exact_separator_defect_response": [defect_response.numerator, defect_response.denominator],
        "independent_modular_ranks": ranks,
        "single_entry_mutation_row": mutation_row,
        "single_entry_mutation_separator_delta": [mutation_delta.numerator, mutation_delta.denominator],
        "scope": "Exact assembly and characteristic-zero left-separator replay of the complete k3..k6 to j3..j5 necessary invariant-target matrix. Nonmembership of the fixed theta8 momentum defect follows for this projected first-lift equation. Full physical operator equality, off-support j2/j6 spill, k2/k7 correction routes and higher momentum lift remain separate. Physical adjoint action is bound by prior direct-forward canaries, not independently regenerated for every channel here.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set((PRIMARY, TARGET, PRE, matrix_path,
                                                 *(target_path(*sector) for sector in SECTORS),
                                                 *sources)))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
