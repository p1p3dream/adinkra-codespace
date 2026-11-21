#!/usr/bin/env python3
"""Three-group full-coordinate pure fourth defect with source combination."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as first

BASE = first.BASE
MANIFEST = first.MANIFEST
SELECTED = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_defect_full_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_defect_full_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed'] and manifest['total_terms'] == 15
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = first.scalar.frame()
    spinor = first.prior.spinor_maps(g, c, phase, first.cd.charge_dual())
    max_spin = max(first.bound.norm(complex(*value)) for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = first.sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, first.prior.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    momentum = c@g[6]
    paction = [[(rho, first.prior.gaussian(complex(momentum[beta, rho])))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]

    grouped = defaultdict(list)
    for term in manifest['terms']:
        k, branch = term[:2]
        grouped[k, branch].append(term)
    assert {key: len(items) for key, items in grouped.items()} == {
        (6, '84p'): 8, (7, '126'): 4, (7, '36'): 3}
    cache = {}
    bindings = [MANIFEST, phase_path, Path(first.__file__), Path(__file__)]
    out = defaultdict(lambda: [0, 0])
    source_records = forward_records = 0
    source_stats = []
    for group_index, ((k, branch), terms) in enumerate(sorted(grouped.items()), 1):
        label = branch[:2] if branch.startswith('84') else branch
        ext_count = len(list(itertools.combinations(range(9), first.lower.LENGTHS[label])))
        combined = [defaultdict(Fraction) for _ in range(ext_count)]
        for _, _, copy, numerator, denominator in terms:
            rows, receipt_path, payload_path = first.theta8_rows(k, label, copy, cache)
            bindings.extend((receipt_path, payload_path))
            assert len(rows) == ext_count and 60 % denominator == 0
            factor = numerator*(60//denominator)
            for i, row in enumerate(rows):
                for active, radical, value, item_denominator in row:
                    combined[i][tuple(active), tuple(radical)] += factor*Fraction(value, item_denominator)
        records = [[[list(active), list(radical), value.numerator, value.denominator]
                    for (active, radical), value in sorted(row.items()) if value]
                   for row in combined]
        assembly = first.bound.source_bound(records, branch, 8, max_spin)
        assert assembly['source_L1_accumulation_bound'] < 2**53
        exts = list(itertools.combinations(range(9), first.lower.LENGTHS[label]))
        transformed = {ext: first.prior.vector_transport(ext, branch) for ext in exts}
        source = first.prior.source_column(records, exts, transformed, spinor)
        source_records += len(source)
        for (ext, mask), value in source.items():
            source_pair = first.prior.gaussian(value)
            for beta, momentum_row in enumerate(paction):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                    target = mask | bit
                    product = first.mul(source_pair, pvalue)
                    for a, alpha, action in action_pairs[ext][beta]:
                        forward_records += 1
                        re, im = first.mul(product, action)
                        row = out[a, alpha, target]
                        row[0] += orientation*re
                        row[1] += orientation*im
        source_stats.append({'grade': k, 'branch': branch, 'merged_terms': len(terms),
                             'source_keys': len(source),
                             'source_assembly_L1_bound': assembly['source_L1_accumulation_bound']})
        print('group', group_index, '/', len(grouped), branch, k,
              'source', len(source), 'full_keys', len(out), flush=True)
        del source
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in rows)
    assert set(grades) <= {7, 8}
    selected_receipt = json.loads(SELECTED.read_text())
    assert selected_receipt['passed']
    selected_payload = ROOT/selected_receipt['payload']
    assert sha(selected_payload) == selected_receipt['payload_sha256']
    with gzip.open(selected_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    selected_replay = [[a, alpha, mask, re, im]
                       for a, alpha, mask, re, im in rows
                       if first.sextic.selected(a, alpha, mask)]
    assert selected_replay == selected_rows
    bindings.extend((SELECTED, selected_payload))
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-defect-full-payload-v1',
                                 'integer_scale': 60*8*165*5760,
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-defect-full-v1',
              'passed': True, 'common_integer_scale': 60*8*165*5760,
              'source_terms': len(manifest['terms']), 'merged_groups': len(grouped),
              'source_records': source_records, 'forward_records': forward_records,
              'full_target_coordinate_keys_visited': len(out),
              'full_nonzero_target_keys': len(rows),
              'full_nonzero_by_radical_grade': dict(sorted(grades.items())),
              'exact_selected_replay_match': True,
              'exact_integer_target_accumulation': True,
              'source_stats': source_stats,
              'payload': str(PAYLOAD.relative_to(ROOT)), 'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in set(bindings)},
              'boundary': 'Three-group full-coordinate pure t4 s4 defect only. Complete theta-ten correction, other fourth coefficients, physical source constraints and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_nonzero': len(rows), 'grades': dict(sorted(grades.items()))}))


if __name__ == '__main__':
    main()
