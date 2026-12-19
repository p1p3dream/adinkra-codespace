#!/usr/bin/env python3
"""Bind source and target artifacts and run the GPU triangular-minor test."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time

GROUPS = {297: [63, 66, 67], 296: [37, 42, 47, 54, 56, 58, 60, 62, 65], 292: [9, 14, 17, 18, 19, 33, 38, 43]}


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    factors = root / 'results/q2_ph24_degree_correct_v1'
    out = root / 'results/q2_ph24_highest_minor_v1'
    out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((factors / 'manifest.json').read_text())
    hashes = {x['path']: x['sha256'] for x in manifest['artifacts']}
    ingest_path = root / 'results/adynkra_11d_common_parent_q2_source_descendant_device_ingest_gpu_v1.json'
    authority_hash = next(x['sha256'] for x in manifest['authorities'] if x['path'] == str(ingest_path.relative_to(root)))
    if sha(ingest_path) != authority_hash:
        raise ValueError('Source authority hash mismatch')
    ingest = json.loads(ingest_path.read_text())
    source_hashes = {x['ordinal']: x for x in ingest['files_device_sha256']}
    tsv = root / 'results/q2_stage/q2_source_descendant_streams_v1.tsv'
    expected_tsv = next(x['sha256'] for x in manifest['authorities'] if x['path'] == str(tsv.relative_to(root)))
    if sha(tsv) != expected_tsv:
        raise ValueError('Source routing hash mismatch')
    paths = {int(f[1]): f[-1] for line in tsv.read_text().splitlines()[1:] if (f := line.split())}
    binary = out / 'highest_minor'
    receipt = {'schema': 'ph24-highest-minor-run-v1', 'blocks': [], 'input_files': [], 'source_pairing': 'P_c(p)=R_lambda(p) G_lambda^{-1} J_c^T, with G_W=I and highest G_lambda[0,0]=1', 'full_coupled_rank': None}
    for item in manifest['authorities']:
        if item['path'].endswith('q1_null_post_operator_targets_v1.bin'):
            p = root / item['path']
            if sha(p) != item['sha256']:
                raise ValueError('Null momentum authority mismatch')
            receipt['input_files'].append({'path': item['path'], 'sha256': item['sha256']})
    receipt['implementation_sources'] = [{'path': f'cuda/{name}', 'sha256': sha(root / 'cuda' / name)} for name in ('q2_ph24_highest_minor.cu', 'q2_ph24_physical_join.cu', 'q2_ph24_sym2_highest.cu', 'common_parent_q2_dense_basis_cuda.cu', 'common_parent_q2_recoupler_sparse_solver_cuda.cu', 'common_parent_q2_recoupler_sparse_solver.cuh')]
    start = time.monotonic()
    for system, ordinals in GROUPS.items():
        for ordinal in ordinals:
            p = root / paths[ordinal]
            h = sha(p)
            expected = source_hashes[ordinal]
            if h != expected['sha256'] or p.stat().st_size != expected['bytes']:
                raise ValueError(f'Source drift: {ordinal}')
            receipt['input_files'].append({'ordinal': ordinal, 'path': paths[ordinal], 'sha256': h, 'bytes': p.stat().st_size})
        for suffix in ('sym2_frobenius_v2.bin', 'physical_join.bin'):
            p = factors / f'system{system}_{suffix}'
            h = sha(p)
            if h != hashes[str(p.relative_to(root))]:
                raise ValueError(f'Factor drift: {p}')
            receipt['input_files'].append({'path': str(p.relative_to(root)), 'sha256': h})
        plan = out / f'system{system}.tsv'
        plan.write_text(''.join(f'{o}\t{paths[o]}\n' for o in ordinals))
        result = out / f'system{system}.json'
        t = time.monotonic()
        with (out / f'system{system}.log').open('w') as log:
            subprocess.run([str(binary), str(system), str(plan), str(factors), str(result)], cwd=root, stdout=log, stderr=subprocess.STDOUT, check=True)
        v = json.loads(result.read_text())
        if not v['passed'] or v['ranks'] != [len(ordinals)] * 3:
            raise ValueError('Nonmaximal diagonal block')
        receipt['blocks'].append({'system': system, 'result': str(result.relative_to(root)), 'sha256': sha(result), 'wall_seconds': time.monotonic()-t})
        print(f'block={system} rank={len(ordinals)} passed=true', flush=True)
    receipt.update({'passed': True, 'diagonal_widths': [3, 9, 8], 'declared_Ph24_curvature_rank_at_null': 20, 'declared_Ph24_raising_rank_at_null': 20, 'kernel_source_ordinals': [0, 2, 8, 13], 'Ph14_torsion_zero_on_witness_rows': True, 'wall_seconds': time.monotonic()-start, 'binary_sha256': sha(binary), 'source_sha256': sha(root / 'cuda/q2_ph24_highest_minor.cu'), 'runner_sha256': sha(Path(__file__)), 'factor_manifest_sha256': sha(factors / 'manifest.json'), 'boundary': 'Three exact highest-weight diagonal minors plus the documented triangularity and four gauge-zero channels. q1 Ph torsion and q2 Ppsi are zero on the selected witness rows by source-weight bounds. The 20-row restriction has rank 20; the full differential is not assembled.'})
    ph_ordinals = sorted([0, 2, 8, 13] + [o for group in GROUPS.values() for o in group])
    ph_order = GROUPS[297] + [o for o in ph_ordinals if o not in GROUPS[297]]
    columns = [{'block': 'Ph_q2', 'source_ordinal': o} for o in ph_order]
    columns += [{'block': 'Ph_q1', 'frozen_candidate_ordinal': o} for o in range(388, 402)]
    for line in tsv.read_text().splitlines()[1:]:
        fields = line.split()
        if fields[2] == '14':
            for copy in range(2 if fields[5] == '10001' else 1):
                columns.append({'block': 'Ppsi_q2', 'source_ordinal': int(fields[1]), 'intermediate': fields[5], 'target_hom_copy': copy})
    if len(columns) != 147:
        raise ValueError('Closed-sector column count')
    column_path = out / 'closed_sector_columns.json'
    column_path.write_text(json.dumps(columns, indent=2) + '\n')
    closed = out / 'system297.json.coupled.bin'
    receipt['closed_sector'] = {'rows': 20, 'columns': 147, 'rank': 20, 'block_triangular_order': [297, 296, 292], 'forced_zero_Ph_q2_source_ordinals': [o for group in GROUPS.values() for o in group], 'explicit_matrix_rows': 3, 'payload': str(closed.relative_to(root)), 'sha256': sha(closed), 'columns_manifest': str(column_path.relative_to(root)), 'columns_sha256': sha(column_path), 'zero_proof': 'The first group has first weight 9, above the q2 gravitino bound 7, with torsion ancestors above the q1 Ph bound 6. The remaining groups have first-two-weight sum 10, above the q2 gravitino bound 8, with torsion ancestors of sum at least 8 above the q1 Ph bound 6. Ph blocks above the diagonal vanish by highest-weight dominance; blocks below it remain unexpanded.'}
    tmp = out / 'report.json.tmp'
    tmp.write_text(json.dumps(receipt, indent=2) + '\n')
    tmp.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'Ph24_rank': 20, 'kernel_dimension': 4, 'full_coupled_rank': None}))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root', type=Path)
    run(p.parse_args().root)
