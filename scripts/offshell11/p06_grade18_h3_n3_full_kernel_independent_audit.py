#!/usr/bin/env python3
"""Independent complete-dual replay of the grade18 N3 correction kernel."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade18_h3_84_nold_independent_audit as independent
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = P06 / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
SOURCE44 = P06 / "actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade18-h3-n3-full-correction-kernel.json"
OUT = P06 / "actual-image-curvature-fourform-grade18-h3-n3-full-kernel-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fock_source(records: dict, dual: int, inverse: list) -> dict[int, tuple[int, int]]:
    """Reassemble a Morita column, independently of the producer routine."""
    out = defaultdict(lambda: [0, 0])
    for (physical, a, b, c), coeff in records.items():
        x, y = independent.gaussian(coeff)
        for radial, rfactor in independent.radial_w3(a, b, c, dual).items():
            for active, (u, v) in inverse[physical].items():
                cell = out[(active << 8) | radial]
                cell[0] += rfactor * (x * u - y * v)
                cell[1] += rfactor * (x * v + y * u)
    return {key: tuple(value) for key, value in out.items() if value != [0, 0]}


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    copy44 = json.loads(SOURCE44.read_text())
    expected = json.loads(PRODUCER.read_text())
    assert expected["passed"] and copy44["passed"]
    seeds = highest["envelopes"]["84"]["highest_vectors"]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    sources = [independent.source_records(seed, phase, triples) for seed in seeds]
    source84 = defaultdict(complex)
    for key, value in sources[1].items():
        source84[key] -= 13 * value
    for key, value in sources[2].items():
        source84[key] += 9 * value
    source84 = {key: value for key, value in source84.items() if value}
    source44 = {(physical, a, b, c): complex(re, im)
                for physical, a, b, c, re, im in copy44["source_records"]}
    assert [len(source84), len(source44)] == expected["source_record_supports"]
    _, inverse = cd.read_join()
    b8 = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    saved = {entry["dual"]: entry for entry in expected["active_dual_diagnostics"]}
    support = [0, 0]
    active = 0
    source_columns = (source84, source44)
    for dual in range(256):
        row = []
        for i, source in enumerate(source_columns):
            fock = fock_source(source, dual, inverse)
            q8 = mrow.project(fock, 8) if fock else {}
            q3 = mrow.project(fock, 3) if fock else {}
            projected = nrow.b8_apply_int(q3, b8, charge) if q3 else {}
            residual = nrow.subtract_scaled(projected, q3, 15360)
            assert not q8 and not residual
            support[i] += len(fock)
            row.append({"fock_support": len(fock), "q8_support": len(q8),
                        "q3_support": len(q3), "nold_support": len(residual)})
        if any(x["fock_support"] for x in row):
            active += 1
        if dual in saved:
            assert saved[dual]["sources"] == row
        else:
            assert all(not x["q3_support"] for x in row)
        if dual % 32 == 0:
            print(f"independent dual {dual}/256", flush=True)
    assert len(saved) <= active <= 256
    assert expected["M_plus_M_minus_and_N_old_rank"] == 2
    report = {
        "schema": "p06-grade18-h3-n3-full-kernel-independent-audit-v1",
        "passed": True,
        "dual_columns_checked": 256,
        "source_record_supports": [len(source84), len(source44)],
        "total_fock_column_supports": support,
        "active_dual_columns": active,
        "exact_null_vectors": [[0, -13, 9, 0], [0, 0, 0, 1]],
        "rank_lower_bound_source": str(independent.PRODUCER.relative_to(ROOT)),
        "producer_sha256": sha(PRODUCER),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, PHASE, SOURCE44, PRODUCER, cd.JOIN)},
        "scope": "Independent all-256 radial-dual source/M/N replay of both surviving reduced-left N3 type768 lines. Prior two-row nonzero minor gives rank at least two inside this four-copy reduced-left isotypic block. Other reduced-left types coupled to the right-active spectator are not classified; no full total-type768 correction or Fhat target-column conclusion is inferred."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), flush=True)


if __name__ == "__main__":
    main()
