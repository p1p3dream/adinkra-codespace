#!/usr/bin/env python3
"""Independent integer forward replay of the coupled theta2 first lift."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
WITNESS = BASE / 'coupled_vector_320_theta2_first_lift_witness_v1.json'
HIGHEST = BASE / 'coupled_vector_320_theta2_theta4_highest_v1.json'
OUT = BASE / 'coupled_vector_320_theta2_first_lift_independent_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(value):
    return old.gaussian(value)


def product(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def add(out, key, value):
    if value == (0, 0):
        return
    old_value = out.get(key, (0, 0))
    new = old_value[0]+value[0], old_value[1]+value[1]
    if new == (0, 0):
        out.pop(key, None)
    else:
        out[key] = new


def sources(witness, spinor):
    with gzip.open(lower.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    receipt = json.loads(lower.OUT.read_text())
    vector_highest = json.loads(HIGHEST.read_text())['modules']['4']
    result = []
    for j, numerator, denominator in witness['nonzero_correction_terms']:
        coefficient = witness['common_denominator']*numerator//denominator
        assert witness['common_denominator']*numerator % denominator == 0
        label = witness['correction_column_labels'][j]
        if j < 30:
            branch, radical, copy = label
            module = branch[:2] if branch.startswith('84') else branch
            index = receipt['modules'][module]['copy_labels'].index([radical, copy])
            length = lower.LENGTHS[module]
            exts = list(itertools.combinations(range(9), length))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = old.source_column([row[index] for row in payload[module]],
                                       exts, transformed, spinor)
        else:
            _, radical, copy, leg = label
            seed = vector_highest[str(radical)]['scalar']['basis'][copy]
            one = [[[rad, act, value, 1] for rad, act, value in seed]]
            source = old.source_column(one, [()], {(): {leg: 1}}, spinor)
        result.append((j, coefficient, source))
    return result


def main():
    assert not OUT.exists()
    witness = json.loads(WITNESS.read_text())
    assert witness['passed'] and witness['full_real_and_imaginary_residual_zero']
    witness['common_denominator'] = math.lcm(*(
        denominator for _, _, denominator in witness['nonzero_correction_terms']))
    assert witness['common_denominator'] == 5760
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    terms = sources(witness, spinor)
    old_externals = {external for j, _, source in terms if j < 30
                     for external, _ in source}
    old_actions = {}
    for external in old_externals:
        _, U = jet.matrices(gamma, c, metric, external)
        old_actions[external] = [[(a, alpha, pair(U[a][alpha, beta]))
                                  for a in range(11) for alpha in range(32)
                                  if U[a][alpha, beta]]
                                 for beta in range(32)]
    raw = {}
    records = 0
    for j, coefficient, source in terms:
        for (external, mask), value in source.items():
            value_pair = pair(value)
            for beta in range(32):
                if not (mask >> beta & 1):
                    continue
                triple = mask ^ (1 << beta)
                orientation = -1 if (mask & ((1 << beta)-1)).bit_count() & 1 else 1
                factor = coefficient*orientation
                if j < 30:
                    for a, alpha, value_u in old_actions[external][beta]:
                        z = product(value_pair, value_u)
                        add(raw, (triple, a, alpha),
                            (factor*z[0], factor*z[1]))
                        records += 1
                else:
                    for alpha in range(32):
                        value_c = c[alpha, beta]
                        if value_c:
                            add(raw, (triple, external, alpha),
                                (factor*value_pair[0]*int(value_c),
                                 factor*value_pair[1]*int(value_c)))
                            records += 1
    # Project each theta3 coefficient from the raw combined image.
    projected = {}
    triples = {key[0] for key in raw}
    for triple in triples:
        trace = [(0, 0) for _ in range(32)]
        for a in range(11):
            for alpha in range(32):
                value = raw.get((triple, a, alpha), (0, 0))
                if value == (0, 0):
                    continue
                for beta in range(32):
                    k = dual_gamma[a][beta, alpha]
                    if k:
                        z = product(value, pair(k))
                        trace[beta] = (trace[beta][0]+metric[a]*z[0],
                                       trace[beta][1]+metric[a]*z[1])
        indices = tuple(i for i in range(32) if triple >> i & 1)
        for a in range(11):
            for alpha in range(32):
                value = raw.get((triple, a, alpha), (0, 0))
                result = [11*value[0], 11*value[1]]
                for beta in range(32):
                    k = dual_gamma[a][alpha, beta]
                    if k and trace[beta] != (0, 0):
                        z = product(pair(k), trace[beta])
                        result[0] -= z[0]
                        result[1] -= z[1]
                if result != [0, 0]:
                    projected[(a, alpha, indices)] = tuple(result)
    low_receipt = json.loads(low.OUT.read_text())
    source = lift.source_matrices(low.channel_sources(g, c, h),
                                  low_receipt['kernel_basis'][0])
    _, defect = lift.defect(source, gamma, c, metric, dual_gamma, c@g[1])
    union = set(projected)|set(defect)
    mismatch = []
    for key in union:
        x = projected.get(key, (0, 0))
        y = defect.get(key, (0, 0))
        value = (x[0]+witness['common_denominator']*y[0],
                 x[1]+witness['common_denominator']*y[1])
        if value != (0, 0):
            mismatch.append((key, value))
            if len(mismatch) == 5:
                break
    assert not mismatch, mismatch
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-first-lift-independent-v1',
        'passed': True,
        'integer_scale': witness['common_denominator'],
        'nonzero_source_terms': len(terms),
        'raw_forward_records': records,
        'raw_target_cells': len(raw),
        'projected_target_cells': len(projected),
        'defect_target_cells': len(defect),
        'union_coordinate_keys_checked': len(union),
        'all_exact_integer_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (WITNESS, HIGHEST, lower.PAYLOAD,
                               Path(__file__))},
        'boundary': ('Independent combined-source forward assembly and '
                     'integer projector replay of the saved first-lift '
                     'witness. Higher momentum orders and physical quotient '
                     'are not tested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'raw_records': records, 'keys': len(union)}))


if __name__ == '__main__':
    main()
