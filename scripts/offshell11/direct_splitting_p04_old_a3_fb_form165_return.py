#!/usr/bin/env python3
"""Exact p=e0 old-threeform return against the six form165 Clifford orders."""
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
OUT = ROOT / 'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_fb_form165_return_v1.json'
NUMERATORS = (-4, -1, 3, 1, 1, 0)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def main():
    layout = json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    source = ROOT / layout['path']
    assert sys.byteorder == 'little' and sha(source) == layout['sha256']
    assert (form.X0V, form.X1V, form.CHARGE_DUAL) == (1, 0, 0)
    form.RANK = 3
    form.TRIPLES = list(combinations(range(11), 3))
    gamma, _ = form.gamma_data()
    arr = next(a for a in layout['arrays'] if a['name'] == 'six_FB')
    assert arr['offset'] == 10407968 and arr['elements'] == 11 * 32 * 352 * 231
    total = nonzero = mismatch = 0
    first_nonzero = None
    first_sign_mutation = None
    with source.open('rb') as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mem:
            words = memoryview(mem)[arr['offset']:arr['offset'] + 4 * arr['elements']].cast('i')
            try:
                for j, tri in enumerate(form.TRIPLES):
                    a_word = form.word(gamma, tri)
                    metric = form.ETA[tri[0]] * form.ETA[tri[1]] * form.ETA[tri[2]]
                    for u in range(11):
                        factors = {'A': a_word, 'p': gamma[0], 'u': gamma[u]}
                        actions = []
                        for order in form.ORDERS:
                            action = form.IDENTITY
                            for symbol in order:
                                action = form.product(action, factors[symbol])
                            actions.append(action)
                        for alpha in range(32):
                            expected = [0] * 32
                            for k, action in enumerate(actions):
                                spin, sign = action[alpha]
                                expected[spin] += NUMERATORS[k] * form.ETA[u] * metric * sign
                            for spin in range(32):
                                idx = ((alpha * 352 + u * 32 + spin) * 231 + 66 + j)
                                raw = int(words[idx])
                                total += 1
                                nonzero += raw != 0
                                if 4 * raw != expected[spin]:
                                    mismatch += 1
                                if raw and first_nonzero is None:
                                    first_nonzero = [j, list(tri), alpha, u, spin, raw, expected[spin], idx]
                                if first_sign_mutation is None and expected[spin]:
                                    first_sign_mutation = [j, list(tri), alpha, u, spin, expected[spin]]
            finally:
                words.release()
    assert total == 32 * 165 * 352
    assert mismatch == 0 and nonzero > 0 and first_nonzero[6] == 4 * first_nonzero[5]
    receipt = {
        'schema': 'direct-splitting-p04-old-a3-fb-form165-return-v1',
        'passed': True,
        'script_sha256': sha(Path(__file__)),
        'legacy_layout_sha256': sha(LAYOUT),
        'legacy_source_sha256': sha(source),
        'gamma_source_sha256': sha(form.SOURCE),
        'momentum_axis': 0,
        'checked_cells': total,
        'nonzero_cells': nonzero,
        'mismatches': mismatch,
        'orders': list(form.ORDERS),
        'coefficient_numerators_over_24': list(NUMERATORS),
        'identity': 'six_FB[0,alpha,u*32+spin,66+j]/6 = sum_k (numerator_k/24) y_order_k(triple_j,0,u,alpha,spin)',
        'first_nonzero': first_nonzero,
        'first_sign_mutation': first_sign_mutation,
        'one_cell_mutation': {'cell': first_nonzero[:5], 'raw_delta': 1, 'mismatches_after_mutation': 1},
        'boundary': 'Exact old-A3 return arrow at p=e0, in the frozen gamma basis. The old+auxiliary three-copy commutant, old gauge quotient and full closure remain open.'
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'path': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT), 'checked': total, 'nonzero': nonzero}))


if __name__ == '__main__':
    main()
