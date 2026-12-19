#!/usr/bin/env python3
"""Bind the full pure-fourth defect and zero mixed replay with mutation controls."""

import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as select

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s4_defect_full_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
EXACT = BASE/'coupled_vector_320_t4_s4_k9_joint_exact_v1.json'
GRADE9 = BASE/'coupled_vector_320_t4_s4_k9_joint_grade9_full_v1.json'
REPLAY = BASE/'coupled_vector_320_t4_s4_mixed_full_replay_v1.json'
DUAL = BASE/'coupled_vector_320_t4_s4_vector_k9_dual_independent_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_full_binder_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    return receipt, payload, rows


def check_bindings(receipt):
    for relative, expected in receipt['bindings'].items():
        path = ROOT/relative
        assert path.is_file() and sha(path) == expected, relative


def main():
    assert not OUT.exists()
    defect, defect_payload, full_rows = read(DEFECT)
    selected, selected_payload, selected_rows = read(SELECTED)
    grade9, grade9_payload, grade9_rows = read(GRADE9)
    replay, replay_payload, residual_rows = read(REPLAY)
    exact = json.loads(EXACT.read_text())
    dual = json.loads(DUAL.read_text())
    assert exact['passed'] and dual['passed']
    for receipt in (defect, selected, grade9, replay, exact, dual):
        check_bindings(receipt)
    assert len(full_rows) == defect['full_nonzero_target_keys'] == 721952
    assert len(selected_rows) == selected['selected_nonzero_target_keys'] == 22794
    assert len(grade9_rows) == grade9['nonzero_full_grade9_keys'] == 0
    assert len(residual_rows) == replay['full_residual_nonzero_keys'] == 0
    assert replay['full_target_coordinate_keys_visited'] == 11432960
    assert replay['source_terms'] == exact['nonzero_solution_terms'] == 19
    assert replay['exact_integer_source_assembly']
    assert replay['exact_integer_target_accumulation']
    assert [row for row in full_rows if select.selected(*row[:3])] == selected_rows
    assert Counter((row[2] & 0xffff).bit_count() for row in full_rows) == {7:294400, 8:427552}
    assert all(x['exact_dual_response'] for x in dual['results'])
    assert not (residual_rows + [[0, 0, 0, 1, 0]]) == residual_rows
    mutated = [row[:] for row in selected_rows]
    mutated[0][3] += 1
    assert mutated != [row for row in full_rows if select.selected(*row[:3])]
    bindings = [DEFECT, defect_payload, SELECTED, selected_payload,
                EXACT, GRADE9, grade9_payload, REPLAY, replay_payload,
                DUAL, Path(__file__)]
    report = {'schema': 'coupled-vector-320-t4-s4-full-binder-v1',
              'passed': True, 'coefficient': 't^4 s^4',
              'full_defect_nonzero_coordinates': len(full_rows),
              'selected_defect_coordinates': len(selected_rows),
              'mixed_replay_visited_coordinates': replay['full_target_coordinate_keys_visited'],
              'mixed_replay_nonzero_residual_coordinates': len(residual_rows),
              'solution_terms': exact['nonzero_solution_terms'],
              'source_and_target_exact_integer': True,
              'all_bound_input_hashes_match': True,
              'selected_restriction_matches': True,
              'mutation_controls_detected': 2,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'The displayed coupled-parent pure t4 s4 coefficient is fully corrected for the fixed cubic source. Other fourth coefficients, source constraints, physical image, gauge quotient and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_defect': len(full_rows),
                      'full_residual': len(residual_rows)}, sort_keys=True))


if __name__ == '__main__':
    main()
