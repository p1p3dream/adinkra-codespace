#!/usr/bin/env python3
"""Complete exterior-rotor support audit above height 13 on grade12 residual5."""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

from p06_grade12_h15_source_jet_compression import ROOT, P06, PATHS, residual_basis
from p06_grade14_h8_q1_dual_target_probe import read, write

MANIFESTS = {
    15: P06 / 'actual-image-curvature-fourform-grade12-h15-eleven-formal-source-manifest.json',
    17: P06 / 'actual-image-curvature-fourform-grade12-h17-eleven-formal-source-manifest.json',
}
OPTIONS = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
SOURCE_OPTIONS = P06 / 'actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin'
EXE = ROOT / 'results/p06_grade12_filtered_rotor_d18'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-source-dual-target-preflight.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-post-h13-actual-jet-height-ceiling.json'
LOG = re.compile(r'input=(\d+) candidates=(\d+) nonzero=(\d+) output=(\d+)')


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(source: Path, radical: int, out: Path) -> dict:
    process = subprocess.run([str(EXE), str(source), str(OPTIONS), str(out),
                              str(radical)], capture_output=True, text=True, check=True)
    match = LOG.fullmatch(process.stdout.strip())
    assert match, process.stdout
    counts = {key: int(value) for key, value in zip(
        ('input', 'candidates', 'intermediate_nonzero', 'output'), match.groups())}
    payload = read(out, b'P06F14O1')
    assert len(payload) == counts['output']
    counts['output_sha256'] = sha(out)
    return counts


def main() -> None:
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    manifests = {height: json.loads(path.read_text()) for height, path in MANIFESTS.items()}
    assert all(item['passed'] for item in data.values())
    assert all(item['passed'] and len(item['entries']) == 11 for item in manifests.values())
    assert OPTIONS.read_bytes() == SOURCE_OPTIONS.read_bytes()
    assert json.loads(H7.read_text())['passed'] and json.loads(H9.read_text())['passed']
    branches = {}
    active_by_height = {}
    for height, manifest in manifests.items():
        active_by_height[height] = set()
        for branch in ('plus', 'minus'):
            names, basis = residual_basis(data, branch)
            active = {entry['name'] for entry in manifest['entries']
                      if any(vector[names.index(entry['name'])] for vector in basis)}
            assert len(active) == (5 if height == 15 else 7)
            if not active_by_height[height]:
                active_by_height[height] = active
            else:
                assert active_by_height[height] == active
            branches.setdefault(branch, {})[f'h{height}_candidate_channels'] = sorted(active)
    table = []
    inputs = [*PATHS.values(), *MANIFESTS.values(), OPTIONS, SOURCE_OPTIONS,
              EXE, H7, H9]
    with tempfile.TemporaryDirectory(prefix='p06-grade12-height-ceiling-') as directory:
        temporary = Path(directory)
        for initial_height, manifest in manifests.items():
            for entry in manifest['entries']:
                if entry['name'] not in active_by_height[initial_height]:
                    continue
                source = ROOT / entry['formal_payload']
                assert sha(source) == entry['formal_payload_sha256']
                inputs.append(source)
                for radical in range(entry['radical_degree'],
                                     min(entry['formal_degree'], 16) + 1, 2):
                    height = initial_height + 2 * (radical - entry['radical_degree'])
                    output = temporary / f'h{height}-{entry["name"]}.bin'
                    stats = run(source, radical, output)
                    assert stats['input'] == entry['formal_support']
                    assert stats['candidates'] > 0
                    assert stats['output'] == 0
                    table.append({
                        'height': height, 'name': entry['name'],
                        'formal_degree': entry['formal_degree'],
                        'radical_degree': radical,
                        **stats,
                    })
        assert sorted(set(row['height'] for row in table)) == [15, 17, 19, 21, 23]
        assert len(table) == 24
        q2_entry = next(entry for entry in manifests[15]['entries']
                        if entry['name'] == 'q2-theta16-00010-extra')
        q1_entry = next(entry for entry in manifests[17]['entries']
                        if entry['name'] == 'q1-theta14-00100-extra')
        controls = []
        for label, entry, radical in (
            ('h15_q2_single_word', q2_entry, 11),
            ('h17_q1_single_word', q1_entry, 13),
        ):
            source = read(ROOT / entry['formal_payload'], b'P06F14I1')
            first_mask = next(iter(source))
            one = temporary / f'{label}-input.bin'
            output = temporary / f'{label}-output.bin'
            write(one, b'P06F14I1', {first_mask: 1})
            stats = run(one, radical, output)
            assert stats['output'] > 0
            controls.append({'label': label, 'mask': first_mask,
                             'radical_degree': radical, **stats})
        for label, name, radical in (
            ('q4_lower_n7', 'q4-theta20-00010', 7),
            ('q6_lower_n5', 'q6-theta24-00010', 5),
        ):
            entry = next(x for x in manifests[15]['entries'] if x['name'] == name)
            stats = run(ROOT / entry['formal_payload'], radical,
                        temporary / f'{label}-output.bin')
            assert stats['output'] > 0
            controls.append({'label': label, 'radical_degree': radical, **stats})
    for branch in ('plus', 'minus'):
        branches[branch]['post_h13_source_dimension'] = 5
        branches[branch]['actual_split_jet_rank_at_every_higher_height'] = 0
        branches[branch]['global_actual_split_source_height_ceiling'] = 13
    report = {
        'schema': 'p06-grade12-post-h13-actual-jet-height-ceiling-v1',
        'passed': True,
        'branches': branches,
        'all_active_higher_block_tests': table,
        'positive_controls': controls,
        'no_later_height_reason': 'Each active source is tested at every same-parity radical degree through min(formal_degree,16). Higher radical degree is impossible in the 16-dimensional radical spinor. Inactive channels have identically zero source coefficient on the post-h13 five-plane in both branches.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in sorted(set(inputs))},
        'scope': 'Exact actual split source-jet height ceiling 13 on the homogeneous grade12 strict regular-G4 post-h13 five-plane and common physical84 input. Filtered exterior rotor sees every possible higher radical block and proves it zero before Fhat/right-Q. This does not certify full h<=13 selector quotient, image existence, mixed grades, poles, or off-shell closure.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
