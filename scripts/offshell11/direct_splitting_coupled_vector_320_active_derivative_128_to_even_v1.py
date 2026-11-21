#!/usr/bin/env python3
"""Exact active derivative matrices from physical 128 into physical 44+84."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as adapter

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_physical128_active_join_v1.json"
TARGET = BASE / "coupled_vector_320_physical84_active_join_v1.json"
OUT = BASE / "coupled_vector_320_active_derivative_128_to_even_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert sha(adapter.JOIN) == adapter.JOIN_SHA
    assert json.loads(SOURCE.read_text())["passed"]
    assert json.loads(TARGET.read_text())["passed"]
    rows, columns = adapter.read_join()
    even_index = {}
    for physical in range(128):
        for state, coefficient in rows[physical].items():
            even_index.setdefault(state, []).append((physical, coefficient))
    entries = []
    per_generator = []
    for generator in range(16):
        before = len(entries)
        for source in range(128):
            result = {}
            for state, coefficient in columns[128 + source].items():
                step, target = adapter.g_act(generator, state)
                if not step:
                    continue
                for physical, dual in even_index.get(target, []):
                    value = adapter.zmul(dual, coefficient)
                    value = (step * value[0], step * value[1])
                    result[physical] = adapter.zadd(result.get(physical, (0, 0)), value)
            for physical, (real, imag) in sorted(result.items()):
                if real or imag:
                    entries.append([generator, source, physical, real, imag])
        per_generator.append(len(entries) - before)
    assert entries and all(n > 0 for n in per_generator)
    assert all(v % 16 == 0 for item in entries for v in item[3:])
    report = {
        "schema": "coupled-vector-320-active-derivative-128-to-even-v1",
        "passed": True,
        "source_dimension": 128,
        "target_dimensions": {"44": 44, "84": 84},
        "active_generators": 16,
        "physical_inverse_composition_scale": 192,
        "nonzero_entries": len(entries),
        "nonzero_entries_by_generator": per_generator,
        "maximum_absolute_numerator": max(abs(v) for item in entries for v in item[3:]),
        "entries": entries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (adapter.JOIN, SOURCE, TARGET, Path(adapter.__file__),
                          Path(__file__))},
        "boundary": "Exact 16 active formal generator matrices from physical 128 to 44+84, with Gaussian numerators over 192. This is the active factor of the degree-one coupled equation, not its external 320 operator or full DVR matrix.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "entries": len(entries), "by_generator": per_generator}))


if __name__ == "__main__":
    main()
