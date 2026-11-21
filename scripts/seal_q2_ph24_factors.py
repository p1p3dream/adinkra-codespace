#!/usr/bin/env python3
"""Seal bounded GPU factor results. Host work is integrity and metadata only."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile

SYSTEMS = (289, 291, 292, 296, 297)


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def last_json(p):
    for line in reversed(p.read_text().splitlines()):
        if line.startswith('{'):
            return json.loads(line)
    raise ValueError(f'No receipt in {p}')


def seal(root):
    root = root.resolve()
    out = root / 'results/q2_ph24_degree_correct_v1'
    checks = []
    records = []
    for system in SYSTEMS:
        highest = out / f'system{system}_highest.bin'
        replay = out / f'system{system}_highest_replay.bin'
        with (out / f'system{system}_highest_replay.log').open('w') as log:
            subprocess.run([str(out / 'highest_calibrated'), str(system), str(replay)], cwd=root, stdout=log, check=True)
        if digest(highest) != digest(replay):
            raise ValueError(f'Highest replay differs: {system}')
        hw = last_json(out / f'system{system}_highest_replay.log')
        fr = last_json(out / f'system{system}_frobenius_full.log')
        physical = json.loads((out / f'system{system}_physical_join.json').read_text())
        if fr['schema'] != 'adynkra-11d-q2-ph24-sym2-full-frame-device-v3':
            raise ValueError('Old reciprocal receipt schema')
        if not all(x['passed'] for x in (hw, fr, physical)):
            raise ValueError('Failed factor receipt')
        if physical['scatter_comparison_residuals'] or physical['coordinate_and_trace_residuals']:
            raise ValueError('Join residual')
        if system in (289, 291) and (physical['physical_routes'] or not physical['alternate_weight0_routes'] or not physical['mutated_routes']):
            raise ValueError('Gauge calibration')
        records.append({'system': system, 'highest': hw, 'reciprocal': fr, 'physical': physical, 'highest_replay_sha256_equal': True})
    # Corrupt metadata only. Coefficient perturbations are performed by kernels.
    payload = (out / 'system292_sym2_frobenius_v2.bin').read_bytes()
    with tempfile.TemporaryDirectory(prefix='ph24-header-tests-') as tmp:
        tmp = Path(tmp)
        cases = {'truncated_header': payload[:20], 'wrong_magic': b'INVALID!' + payload[8:],
                 'wrong_version': payload[:8] + struct.pack('<I', 2) + payload[12:],
                 'wrong_target_dimension': payload[:16] + struct.pack('<I', 64) + payload[20:],
                 'truncated_terms': payload[:-1]}
        for name, blob in cases.items():
            src = tmp / f'{name}.bin'
            dst = tmp / (name + "_out")
            src.write_bytes(blob)
            r = subprocess.run([str(out / 'physical_join'), str(src), str(dst)], cwd=root, capture_output=True, text=True)
            if r.returncode == 0 or dst.with_suffix('.bin').exists():
                raise ValueError(f'Invalid metadata accepted: {name}')
            checks.append({'name': name, 'rejected': True, 'stderr': r.stderr.strip()})
    gauge = json.loads((out / 'gauge_channels.json').read_text())
    if not gauge['passed'] or gauge['overflow'] or gauge['null_curvature_residuals'] or gauge['coherent_mutations_detected'] != 56:
        raise ValueError('Gauge polynomial gate')
    artifacts = []
    for system in SYSTEMS:
        for suffix in ('highest.bin', 'highest_replay.bin', 'highest_replay.log', 'sym2_frobenius_v2.bin', 'frobenius_full.log', 'physical_join.bin', 'physical_join.json'):
            artifacts.append(out / f'system{system}_{suffix}')
    artifacts += [out / name for name in ('gauge_channels.json', 'highest_calibrated', 'frobenius_all_device', 'physical_join', 'gauge_channels')]
    sources = [root / 'cuda' / name for name in ('q2_ph24_gauge_channel_certificate.cu', 'q2_ph24_sym2_highest.cu', 'q2_ph24_sym2_frobenius.cu', 'q2_ph24_physical_join.cu', 'common_parent_q2_dense_basis_cuda.cu', 'common_parent_q2_recoupler_sparse_solver_cuda.cu', 'common_parent_q2_recoupler_sparse_solver.cuh')]
    sources += [root / 'scripts/seal_q2_ph24_factors.py']
    authorities = [root / 'results/q2_stage/q2_source_descendant_streams_v1.tsv', root / 'results/adynkra_11d_common_parent_q2_source_descendant_device_ingest_gpu_v1.json', root / 'results/q1_null_post_operator/q1_null_post_operator_targets_v1.bin']
    def bind(paths):
        return [{'path': str(p.relative_to(root)), 'bytes': p.stat().st_size, 'sha256': digest(p)} for p in paths]
    result = {'schema': 'ph24-degree-correct-factor-manifest-v1', 'passed': True,
              'status': 'calibrated target factors complete; source and coupled assembly incomplete',
              'equation': 'Fh(D_plus Ph_q2 + D_minus Ph_q1 - Q_hpsi Ppsi_q2)',
              'sector_columns': [24, 14, 109], 'output_bidegree': {'momentum': 4, 'exterior': 14},
              'source_join_complete': False, 'coupled_rank': None, 'irreducibility_proven': False,
              'gauge_zero_source_ordinals_at_null': [0, 2, 8, 13], 'factor_receipts': records,
              'gauge_polynomial_receipt': gauge, 'negative_metadata_tests': checks,
              'artifacts': bind(artifacts), 'sources': bind(sources), 'authorities': bind(authorities),
              'diagnostics_not_accepted': ['system*_sym2_frobenius_v1.bin: endpoint-only intermediate frame', 'Frobenius null_support: historical weight-functional substitution, not calibrated physical vector coordinates'],
              'boundaries': ['No source embedding/dual-projection pairing certificate yet', 'No Ph q1 torsion or Ppsi q2 target contribution assembled', '147 columns describe the physical h/psi sector, not an unrestricted off-shell category', 'Gram-derived reciprocal identity is not a serialized-table replay', 'Coefficient arithmetic is GPU; host orchestration, hashing, I/O and compilation remain CPU']}
    tmp = out / 'manifest.json.tmp'
    tmp.write_text(json.dumps(result, indent=2) + '\n')
    tmp.replace(out / 'manifest.json')
    print(json.dumps({'passed': True, 'systems': len(SYSTEMS), 'negative_tests': len(checks), 'source_join_complete': False, 'coupled_rank': None}))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root', type=Path)
    seal(p.parse_args().root)
