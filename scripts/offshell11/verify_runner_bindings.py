#!/usr/bin/env python3
"""Read-only audit of the five component runner receipts and their local inputs."""
import hashlib
import json
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FAMILIES = (
    'component_susy_gauge_polynomial_v1',
    'component_susy_euler_polynomial_v1',
    'component_boson_closure_gauge_homotopy_v1',
    'component_fermion_closure_euler_homotopy_v1',
    'component_reducibility_closure_homotopy_v1',
)
EXPECTED_CHECKS = {
    'component_susy_gauge_polynomial_v1': 51667968,
    'component_susy_euler_polynomial_v1': 171730944,
    'component_boson_closure_gauge_homotopy_v1': 309920688,
    'component_fermion_closure_euler_homotopy_v1': 719634432,
    'component_reducibility_closure_homotopy_v1':
        [5947392, 25299648, 702768, 5808, 65421312],
}


def sha(path):
    before = path.stat()
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (
        after.st_size, after.st_mtime_ns, after.st_ino
    ):
        raise RuntimeError(f'changed during hash: {path}')
    return digest.hexdigest()


def audit():
    families = {}
    for family in FAMILIES:
        directory = ROOT / 'results' / family
        receipt_path = directory / 'validation_report.json'
        receipt = json.loads(receipt_path.read_text())
        sources = []
        stages = []
        for name, expected in sorted(receipt['source_and_binary_hashes'].items()):
            path = ROOT / name
            actual = sha(path)
            sources.append({'path': name, 'expected': expected, 'actual': actual,
                            'matched': actual == expected})
        for stage in receipt['stages']:
            mode = stage['mode']
            items = []
            for suffix, key in (('.json', 'report_sha256'), ('.log', 'log_sha256'),
                                ('.json.bin', 'payload_sha256')):
                path = directory / (mode + suffix)
                actual = sha(path)
                items.append({'path': str(path.relative_to(ROOT)),
                              'expected': stage[key], 'actual': actual,
                              'matched': actual == stage[key]})
            report = json.loads((directory / (mode + '.json')).read_text())
            log = (directory / (mode + '.log')).read_text()
            invariants = {
                'passed_flag': report.get('passed') is True,
                'zero_bad': report.get('bad') == 0,
                'prototype_boundary': report.get('prototype_only') is True,
                'complete_expected_checks':
                    report.get('coefficient_checks') == EXPECTED_CHECKS[family],
                'sanitizer_clean': mode not in ('memcheck', 'synccheck')
                    or 'ERROR SUMMARY: 0 errors' in log,
            }
            stages.append({'mode': mode, 'files': items, 'invariants': invariants,
                           'passed': all(x['matched'] for x in items)
                           and all(invariants.values())})
        canonical = sha(directory / 'device.json.bin')
        families[family] = {
            'receipt_sha256': sha(receipt_path),
            'reported_passed': receipt.get('passed'),
            'reported_prototype_only': receipt.get('prototype_only'),
            'sources': sources,
            'stages': stages,
            'canonical_payload_sha256': canonical,
            'canonical_matches_stages': all(canonical == stage['files'][2]['actual']
                                            for stage in stages),
        }
        families[family]['binding_passed'] = (
            receipt.get('passed') is True and receipt.get('prototype_only') is True
            and all(x['matched'] for x in sources)
            and all(x['passed'] for x in stages)
            and families[family]['canonical_matches_stages']
            and {s['mode'] for s in stages} ==
                {'memcheck', 'synccheck', 'device', 'replay'}
        )
    return {'schema': 'offshell11-runner-bindings-v2', 'packet': 'P00',
            'scope': 'historical local hash binding only, no producer replay',
            'families': families,
            'binding_passed': all(x['binding_passed'] for x in families.values())}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='compare against the saved v2 receipt without writing')
    args = parser.parse_args()
    result = audit()
    output = ROOT / 'docs/11d-offshell-work/P00/runner-bindings-v2.json'
    if args.check:
        saved = json.loads(output.read_text())
        if result != saved:
            raise SystemExit('Runner bindings drifted from the saved v2 receipt')
    else:
        with output.open('x') as stream:
            json.dump(result, stream, indent=2, sort_keys=True)
            stream.write('\n')
    print(json.dumps({'binding_passed': result['binding_passed'],
                      'family_count': len(result['families']),
                      'source_files': sum(len(x['sources']) for x in result['families'].values()),
                      'stage_files': sum(sum(len(s['files']) for s in x['stages'])
                                         for x in result['families'].values())}))
