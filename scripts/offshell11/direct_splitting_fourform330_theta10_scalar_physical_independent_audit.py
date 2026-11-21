#!/usr/bin/env python3
"""Independent reverse-mask contraction of the full physical degree-ten source."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_image as image

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
GROUPS = ('k0_84p', 'k1_36', 'k1_126', 'k2_84n')
OUT = BASE / 'theta10_19term_scalar_physical_independent_audit.json'


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    target = json.loads((BASE / 'theta10_leading_scalar_target_j0.json').read_text())['coordinate_mask']
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6], *h]
    metric = [1, -1, *([1] * 9)]
    # Reverse target lookup: only source words containing the target can contribute.
    lookup = {}
    for form, ext in enumerate(itertools.combinations(range(11), 4)):
        matrix = jet.matrices(gamma, c, metric, ext)[0]
        for beta in range(32):
            if target >> beta & 1:
                continue
            for rho in range(beta + 1, 32):
                if target >> rho & 1:
                    continue
                value = image.gaussian(matrix[beta, rho])
                if value != (0, 0):
                    lookup[form, target | (1 << beta) | (1 << rho)] = (beta, rho, value)
    total = [0, 0]
    hits = 0
    records = 0
    contribution_by_group = {}
    first = None
    hashes = {}
    for group in GROUPS:
        path = BASE / f'theta10_19term_physical_{group}.bin'
        subtotal = [0, 0]
        with path.open('rb') as handle:
            assert handle.read(8) == b'TH10PHY1'
            count, = struct.unpack('<Q', handle.read(8))
            while count:
                n = min(count, 1 << 17)
                if n == 0:
                    break
                block = handle.read(16 * n)
                assert len(block) == 16 * n
                for form, mask, real, imag in struct.iter_unpack('<IIii', block):
                    item = lookup.get((form, mask))
                    if item is None:
                        continue
                    beta, rho, (ar, ai) = item
                    # Two deletions from the ordered source word.
                    pos_beta = (mask & ((1 << beta) - 1)).bit_count()
                    after_beta = mask ^ (1 << beta)
                    pos_rho = (after_beta & ((1 << rho) - 1)).bit_count()
                    sign = -1 if (pos_beta + pos_rho) & 1 else 1
                    vr = sign * (real * ar - imag * ai)
                    vi = sign * (real * ai + imag * ar)
                    subtotal[0] += vr
                    subtotal[1] += vi
                    hits += 1
                    if first is None and (vr or vi):
                        first = {'form': form, 'mask': mask, 'source': [real, imag],
                                 'delta': [sign * ar, sign * ai], 'contribution': [vr, vi]}
                records += n
                count -= n
            assert handle.read(1) == b''
        contribution_by_group[group] = subtotal
        total[0] += subtotal[0]
        total[1] += subtotal[1]
        hashes[str(path.relative_to(ROOT))] = sha(path)
    assert records == 37_414_272 and hits == 12_192
    assert total == [95_800_320, 0]
    assert first and first['delta'] != [0, 0]
    report = {'schema': 'direct-splitting-fourform330-theta10-scalar-physical-independent-audit-v1',
              'passed': True, 'target_mask': target, 'physical_records': records,
              'reverse_lookup_entries': len(lookup), 'action_hits': hits,
              'contribution_by_group': contribution_by_group, 'scalar': total,
              'one_record_mutation_canary': first,
              'scope': 'Full physical source binary contracted directly with exact Gamma4 bilinear on the radical-zero scalar target. This verifies a nonzero p=0 scalar coordinate, not full P320 derivative, generic momentum, C_sigma or Fhat.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
