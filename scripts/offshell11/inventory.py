#!/usr/bin/env python3
"""Read-only P00 provenance inventory. Does not execute research producers."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def fingerprint(path):
    before = path.stat()
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        magic = stream.read(8)
        digest.update(magic)
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (
        after.st_size, after.st_mtime_ns, after.st_ino
    ):
        raise RuntimeError(f'Input changed during hashing: {path}')
    return {'bytes': after.st_size, 'sha256': digest.hexdigest(),
            'magic_hex': magic.hex()}


def inventory(root):
    source = root / 'docs/11d-offshell-handoff-20261027/SOURCE_INVENTORY.md'
    names = set(re.findall(r'`((?:src|cuda|scripts|results|docs)/[^`]+)`',
                           source.read_text()))
    names.update(('Cargo.toml', 'Cargo.lock', str(source.relative_to(root))))
    records, blockers = {}, []
    pending = list(names)
    while pending:
        name = pending.pop()
        if name in records:
            continue
        path = root / name
        if not path.exists():
            records[name] = {'status': 'missing'}
            blockers.append(f'Missing input: {name}')
        elif path.is_dir():
            records[name] = {'status': 'directory'}
            pending.extend(str(p.relative_to(root)) for p in path.iterdir()
                           if p.is_file() and (p.suffix == '.json' or
                                              p.name == 'device.json.bin'))
        else:
            records[name] = {'status': 'hashed', **fingerprint(path)}
            if path.suffix in ('.cu', '.cuh'):
                for include in re.findall(r'#include\s+"([^"]+)"', path.read_text()):
                    target = (path.parent / include).resolve()
                    if target.is_relative_to(root):
                        pending.append(str(target.relative_to(root)))
            if path.name.endswith('.bin'):
                blockers.append(f'ABI and coefficient identity not independently verified: {name}')
    git = lambda *args: subprocess.check_output(
        ['git', '-C', str(root), *args], text=True).strip()
    return {'schema': 'offshell11-baseline-v1', 'packet': 'P00',
            'status': 'incomplete', 'branch': git('branch', '--show-current'),
            'head': git('rev-parse', 'HEAD'),
            'working_tree': git('status', '--porcelain=v1'),
            'inputs': dict(sorted(records.items())), 'blockers': sorted(blockers),
            'arithmetic_executed': False, 'production_ready': False,
            'gpu_policy': {'production_arithmetic': 'GPU-first exact blocked kernels',
                           'cpu_scope': 'I/O, orchestration, tiny independent controls',
                           'required': ['input-bound exactness proof', 'memory preflight',
                                        'shared-lock and progress inspection',
                                        'measured benchmark', 'complete coverage',
                                        'mutation controls', 'independent verification']}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = inventory(args.root.resolve())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write('\n')
    print(json.dumps({'status': result['status'], 'inputs': len(result['inputs']),
                      'blockers': len(result['blockers'])}))


if __name__ == '__main__':
    main()
