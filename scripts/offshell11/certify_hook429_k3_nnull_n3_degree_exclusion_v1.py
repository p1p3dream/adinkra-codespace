#!/usr/bin/env python3
"""Show the n-null old k3 branch cannot alter the N3 null-symbol readout."""

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_fourform330_d1_84p_n3_action as archived

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
BRIDGE = BASE / 'hook429_k3_old84_intertwiner_bridge_v1.json'
REJECTION = BASE / 'hook429_k3_pnull_probe_frame_rejection_v1.json'
WITNESS = BASE / 'hook429_k3_direct_pnull_l330_witness_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'hook429_k3_nnull_n3_degree_exclusion_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    bridge, rejection, witness, rule = [json.loads(path.read_text()) for path in
                                       (BRIDGE, REJECTION, WITNESS, RULE)]
    assert all(row['passed'] for row in (bridge, rejection, witness, rule))
    assert source_frame.choices(9) == [(0, 1), (1, 1)]
    assert source_frame.choices(10) == [(0, 1), (1, -1)]
    g, charge, gamma, metric, dual = operator.frame()
    assert np.array_equal(gamma[0] + gamma[1], 2 * g[1])
    assert np.array_equal(gamma[0] - gamma[1], 2 * g[6])
    p_count = n_count = 0
    for triple in itertools.combinations(range(9), 3):
        archived_transverse = {
            tuple(2 + axis for axis in archived.TRIPLES[index]): value
            for index, value in archived.external_physical(triple)}
        full_external = source_frame.exterior_numerators(
            'form', (*triple, 9))
        assert len(full_external) == 2 * len(archived_transverse)
        assert all(full_external.get((null_axis, *physical)) == -value
                   for null_axis in (0, 1)
                   for physical, value in archived_transverse.items())
        transverse = gamma[2 + triple[0]] @ gamma[2 + triple[1]] @ gamma[2 + triple[2]]
        p = charge @ (gamma[0] + gamma[1]) @ transverse
        n = charge @ (gamma[0] - gamma[1]) @ transverse
        assert np.array_equal(p.T, -p)
        assert np.array_equal(n.T, -n)
        assert not np.any(p[:16, :]) and not np.any(p[16:, :16])
        assert not np.any(n[16:, :]) and not np.any(n[:16, 16:])
        assert np.count_nonzero(p[16:, 16:]) == 16
        assert np.count_nonzero(n[:16, :16]) == 16
        p_count += 1
        n_count += 1
    assert (p_count, n_count) == (84, 84)
    assert 'inserts formal label' in rule['null_wedge_rule']
    assert rule['full_radical_anticommutator'] == '{D_a,D_b}=-2*s*B[a,b]'
    assert bridge['head_maps'][1]['n_intertwiner_coefficients'] == [
        [3, 1, 0, 1], [0, 1, 0, 1], [-3, 1, 0, 1], [0, 1, 0, 1]]
    assert witness['radical_triple'] == [9, 14, 15]
    assert witness['exact_raw_l330_physical_odd_output']
    report = {
        'schema': 'hook429_k3_nnull_n3_degree_exclusion_v1',
        'passed': True,
        'external_threeform_channels_checked': 84,
        'pnull_gamma_block': 'active-active only',
        'nnull_gamma_block': 'radical-radical only',
        'null_radical_action_at_s0': 'each radical D inserts one formal label',
        'nnull_degree3_source_to_degree3_target_zero': True,
        'nnull_degree3_source_possible_target_degree': 5,
        'abstract_to_archived_polarization_scale': -2,
        'proof': 'The exact orthogonal frame has abstract null legs 9 and 10 equal to physical axes 0 plus and minus 1. Their charge-conjugated four-gamma bilinears are respectively active-active and radical-radical in every transverse three-form channel. The full abstract 9-leg exterior form expands to minus the archived transverse three-form in each of the two orthogonal null-plane axes. This scale is an exterior-frame comparison only and is not used to rescale the rejected archived raw probe. The certified null radical Clifford rule says each radical D inserts one formal label at s=0. Consequently the n-null bilinear raises radical degree three to degree five, or annihilates by exterior repetition; it cannot contribute to N3. The independent direct physical-frame witness supplies a nonzero p-null N3 value on one radical triple.',
        'boundary': 'Degree separation plus a separately certified correct-frame one-triple raw s=0 L330 N3 witness only. The archived raw probe is rejected as a physical scalar readout. The full scalar14 Fhat covector, C_sigma source membership, regular identity, gauge quotient and irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (BRIDGE, REJECTION, WITNESS, RULE, Path(operator.__file__),
                          Path(source_frame.__file__),
                          Path(archived.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'channels': p_count,
                      'nnull_N3': 0}))


if __name__ == '__main__':
    main()
