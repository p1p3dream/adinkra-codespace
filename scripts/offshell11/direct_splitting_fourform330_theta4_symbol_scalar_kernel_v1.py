#!/usr/bin/env python3
"""Test the complete quartic zero-momentum projected-D kernel under L330."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as q4
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta4_symbol_scalar_kernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rank_receipt = BASE / 'theta4_image.json'
    rank = json.loads(rank_receipt.read_text())
    vectors = [v[:30] for v in rank['exact_kernel_basis'] if v[30:] == [0, 0]]
    if rank['exact_rank'] != 26 or len(vectors) != 5:
        raise AssertionError('quartic kernel rank or basis')
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = q4.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    forms = {ext: jet.matrices(gamma, c, metric, ext)[0]
             for ext in itertools.combinations(range(11), 4)}
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        modules = json.load(handle)['modules']
    source_receipt = json.loads(lowering.OUT.read_text())
    sources = []
    labels = []
    for branch in q4.LABELS:
        kind = branch[:2] if branch.startswith('84') else branch
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[kind]))
        transformed = {ext: q4.vector_transport(ext, branch) for ext in exts}
        for j, (radical, copy) in enumerate(source_receipt['modules'][kind]['copy_labels']):
            sources.append(q4.source_column([row[j] for row in modules[kind]],
                                            exts, transformed, spinor))
            labels.append([branch, radical, copy])
    if len(sources) != 30 or labels != rank['source_channel_labels']:
        raise AssertionError('source ABI mismatch')
    rows = []
    outputs = []
    for vector in vectors:
        source = defaultdict(complex)
        for coefficient, column in zip(vector, sources):
            if coefficient:
                for key, value in column.items():
                    source[key] += coefficient * value
        source = {key: value for key, value in source.items() if value}
        output = defaultdict(complex)
        for (form, mask), value in source.items():
            bits = [i for i in range(32) if mask >> i & 1]
            matrix = forms[form]
            for r in range(4):
                for s in range(r + 1, 4):
                    coefficient = matrix[bits[r], bits[s]]
                    if coefficient:
                        reduced = mask ^ (1 << bits[r]) ^ (1 << bits[s])
                        output[reduced] += value * coefficient * (-1 if (r + s - 1) & 1 else 1)
        nonzero = {mask: q4.gaussian(value) for mask, value in output.items() if value}
        outputs.append(nonzero)
        rows.append({'source_support': len(source), 'output_visited': len(output),
                     'output_support': len(nonzero),
                     'first_nonzero': next(iter(nonzero.items()), None)})
    scalar_rows = defaultdict(dict)
    for column, output in enumerate(outputs):
        for mask, pair in output.items():
            for part, value in enumerate(pair):
                if value:
                    scalar_rows[(mask, part)][column] = value
    scalar_rank, scalar_kernel = exact_kernel(scalar_rows, len(vectors))
    report = {'schema': 'direct-splitting-fourform330-theta4-symbol-scalar-kernel-v1',
              'passed': True,
              'source_channels': 30, 'projected_derivative_rank': 25,
              'pure_kernel_dimension': len(vectors), 'basis_checks': rows,
              'scalar_image_rank_on_symbol_kernel': scalar_rank,
              'scalar_kernel_dimension': len(scalar_kernel),
              'scalar_kernel_basis': scalar_kernel,
              'scalar_outputs': [[[mask, *pair] for mask, pair in sorted(output.items())]
                                 for output in outputs],
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (rank_receipt, lowering.OUT, lowering.PAYLOAD,
                                     phase_path, cd.GAMMA, cd.SCREEN)},
              'boundary': 'Full L330 on the exact five-vector Spin9-invariant theta4 p=0 P320 ordinary-derivative kernel. A nonzero symbol scalar is not a first lift or higher-leading conclusion.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'scalar_rank': scalar_rank, 'basis_checks': rows}))


if __name__ == '__main__':
    main()
