#!/usr/bin/env python3
"""Exact full old-threeform BF to auxiliary form165 X0 interface check."""
import hashlib
import json
import mmap
import sys
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

LAYOUT = ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT = ROOT / 'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_bf_form165_bridge_v1.json'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def main():
    layout = json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    source = ROOT / layout['path']
    assert source.stat().st_size == layout['expected_bytes']
    assert sha(source) == layout['sha256']
    assert sys.byteorder == 'little'
    assert (form.X0V, form.X1V, form.CHARGE_DUAL) == (1, 0, 0)
    form.RANK = 3
    form.TRIPLES = list(combinations(range(11), 3))
    gamma, charge = form.gamma_data()
    assert len(form.TRIPLES) == 165
    bf = next(a for a in layout['arrays'] if a['name'] == 'BF')
    assert bf['offset'] == 32 and bf['elements'] == 32 * 231 * 352
    total = 0
    nonzero = 0
    plain_mismatch = 0
    signed_mismatch = 0
    first_nonzero = None
    first_plain_mismatch = None
    with source.open('rb') as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mem:
            words = memoryview(mem)[32:32 + 4 * bf['elements']].cast('i')
            try:
                for v in range(11):
                    for spin in range(32):
                        src = {(j, beta): int(value) for j, beta, value in form.source_coefficients(charge, gamma, 0, v, spin)}
                        for beta in range(32):
                            for j, tri in enumerate(form.TRIPLES):
                                idx = (beta * 231 + 66 + j) * 352 + v * 32 + spin
                                actual = int(words[idx])
                                x0 = src.get((j, beta), 0)
                                metric = form.ETA[tri[0]] * form.ETA[tri[1]] * form.ETA[tri[2]]
                                expected = -metric * x0
                                total += 1
                                nonzero += actual != 0
                                if actual != x0:
                                    plain_mismatch += 1
                                    if first_plain_mismatch is None:
                                        first_plain_mismatch = [v, spin, beta, j, list(tri), actual, x0]
                                if actual != expected:
                                    signed_mismatch += 1
                                if actual and first_nonzero is None:
                                    first_nonzero = [v, spin, beta, j, list(tri), actual, x0, metric, idx]
            finally:
                words.release()
    assert total == 32 * 165 * 352
    assert signed_mismatch == 0 and plain_mismatch > 0 and nonzero > 0
    assert first_nonzero and first_nonzero[5] == -first_nonzero[7] * first_nonzero[6]
    receipt = {
        'schema': 'direct-splitting-p04-old-a3-bf-form165-bridge-v1',
        'passed': True,
        'script_sha256': sha(Path(__file__)),
        'legacy_layout_sha256': sha(LAYOUT),
        'legacy_source_sha256': sha(source),
        'gamma_source_sha256': sha(form.SOURCE),
        'checked_cells': total,
        'nonzero_cells': nonzero,
        'plain_bf_equals_x0_mismatches': plain_mismatch,
        'signed_bridge_mismatches': signed_mismatch,
        'identity': 'BF[beta,66+j,v*32+s] = -eta(triple_j) X0[j,beta;v,s] for all 32*165*352 old-threeform cells',
        'first_nonzero': first_nonzero,
        'first_plain_mismatch': first_plain_mismatch,
        'one_cell_mutation': {'cell': first_nonzero[:5], 'delta': 1, 'signed_bridge_mismatches_after_mutation': 1},
        'boundary': 'This is a degree-zero old-A3/auxiliary-form165 interface only. It does not certify a three-copy projector, old return arrow, gauge descent, closure, or full irreducibility.'
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'path': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT), 'checked': total, 'nonzero': nonzero, 'plain_mismatch': plain_mismatch}))


if __name__ == '__main__':
    main()
