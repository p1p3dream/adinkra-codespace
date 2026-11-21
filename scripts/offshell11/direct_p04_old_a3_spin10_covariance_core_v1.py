#!/usr/bin/env python3
"""Certify spatial Clifford covariance and every archived old-A3 BF row."""

import hashlib
import itertools
import json
import mmap
import struct
from pathlib import Path

from certify_charge_channel_basis import product
from direct_splitting_p04_w320_projected_gauge_rank_search import projected
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "old_a3_spin10_covariance_core_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dense(action):
    result = [[0] * 32 for _ in range(32)]
    for source, (target, sign) in enumerate(action):
        result[target][source] = sign
    return result


def main():
    assert not OUT.exists()
    G = [dense(action) for action in gate.G]
    C = dense(gate.C)
    commutator_cells = 0
    charge_invariance_cells = 0
    for a, b in itertools.combinations(range(1, 11), 2):
        spin = dense(product(gate.G[a], gate.G[b]))
        for c in range(1, 11):
            for i in range(32):
                for j in range(32):
                    lhs = sum(spin[i][k] * G[c][k][j] -
                              G[c][i][k] * spin[k][j] for k in range(32))
                    rhs = 2 * ((c == b) * G[a][i][j] -
                               (c == a) * G[b][i][j])
                    assert lhs == rhs, (a, b, c, i, j)
                    commutator_cells += 1
        for i in range(32):
            for j in range(32):
                value = sum(spin[k][i] * C[k][j] +
                            C[i][k] * spin[k][j] for k in range(32))
                assert value == 0, (a, b, i, j)
                charge_invariance_cells += 1
    assert commutator_cells == 45 * 10 * 32 * 32
    assert charge_invariance_cells == 45 * 32 * 32

    projector_basis_checks = 0
    for a, b in itertools.combinations(range(1, 11), 2):
        spin_action = product(gate.G[a], gate.G[b])

        def twice_generator(vector):
            output = [0] * 352
            for index, value in enumerate(vector):
                if not value:
                    continue
                u, source_spin = divmod(index, 32)
                target_spin, sign = spin_action[source_spin]
                output[32 * u + target_spin] += sign * value
                if u == a:
                    output[32 * b + source_spin] -= 2 * value
                if u == b:
                    output[32 * a + source_spin] += 2 * value
            return output

        for index in range(352):
            unit = [0] * 352
            unit[index] = 1
            assert projected(twice_generator(unit)) == twice_generator(projected(unit))
            projector_basis_checks += 1
    assert projector_basis_checks == 45 * 352

    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    spatial_triples = list(itertools.combinations(range(1, 11), 3))
    all_triples = list(itertools.combinations(range(11), 3))
    rows_checked = 0
    cells_checked = 0
    nonzero_cells = 0
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for triple in spatial_triples:
            boson = 66 + all_triples.index(triple)
            expected = [[0] * 352 for _ in range(32)]
            for position, u in enumerate(triple):
                other = tuple(axis for axis in triple if axis != u)
                action = product(gate.C, gate.word(gate.G, other))
                factor = -(-1 if position % 2 else 1) * gate.ETA[u]
                for source_spin, (return_charge, sign) in enumerate(action):
                    expected[return_charge][32 * u + source_spin] += factor * sign
            for return_charge in range(32):
                for index in range(352):
                    actual = struct.unpack_from(
                        "<i", raw,
                        offset + 4 * ((return_charge * 231 + boson) * 352 + index))[0]
                    assert actual == expected[return_charge][index], (
                        triple, return_charge, index, actual,
                        expected[return_charge][index])
                    cells_checked += 1
                    nonzero_cells += bool(actual)
                rows_checked += 1
    assert rows_checked == 120 * 32
    assert cells_checked == rows_checked * 352
    assert nonzero_cells == rows_checked * 3
    report = {
        "schema": "direct-p04-old-a3-spin10-covariance-core-v1",
        "passed": True,
        "spatial_clifford_commutator_cells": commutator_cells,
        "charge_conjugation_invariance_cells": charge_invariance_cells,
        "W320_projector_generator_basis_checks": projector_basis_checks,
        "archived_spatial_A3_BF_rows_checked": rows_checked,
        "archived_spatial_A3_BF_cells_checked": cells_checked,
        "archived_spatial_A3_BF_nonzero_cells": nonzero_cells,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (LAYOUT, source, Path(gate.__file__),
                         Path(projected.__code__.co_filename), Path(__file__))
        },
        "scope": "Exact Spin(10) Clifford and charge-metric identities, full W320 projector commutation, and complete archived spatial old-A3 BF formula. This certifies the old/new return covariance core, not every auxiliary source/Young projector or the new candidate's complete residual covariance.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), commutator_cells, charge_invariance_cells,
          projector_basis_checks, rows_checked, cells_checked)


if __name__ == "__main__":
    main()
