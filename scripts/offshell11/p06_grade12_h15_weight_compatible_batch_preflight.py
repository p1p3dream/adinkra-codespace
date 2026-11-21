#!/usr/bin/env python3
"""Sixty weight-compatible h15 row candidates on eleven source channels."""
from __future__ import annotations

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h15-eleven-formal-source-manifest.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_filtered_rotor_d18'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h15-weight-compatible-batch-preflight.json'
ROWS = ((11930, 2986), (51653, 7366), (5688, 866), (28728, 12386), (16420, 36), (58512, 49568), (64034, 47650), (17865, 17438), (46342, 5928), (64455, 56891), (13538, 12457), (894, 575), (14275, 14619), (32389, 23340), (40284, 26189), (3824, 8860), (31322, 34738), (39013, 9321), (32608, 62217), (53538, 24866), (6295, 33087), (58601, 51958), (20942, 25711), (63816, 56228), (65125, 65115), (14141, 14143), (18698, 34315), (63870, 59387), (532, 8199), (15004, 19386), (19545, 34157), (61634, 47284), (63399, 64319), (23357, 14191), (4811, 1723), (37854, 25583), (54780, 58877), (44563, 12090), (16039, 12219), (33085, 2679), (42406, 12282), (39279, 12287), (61602, 62138), (22060, 12156), (50475, 40511), (46986, 49067), (57212, 65503), (4627, 4923), (10595, 14911), (21771, 26399), (9016, 14907), (44125, 24303), (61741, 32439), (24099, 47903), (485, 33151), (52360, 52938), (21642, 11750), (60301, 61359), (34117, 19773), (60296, 61354))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed'] and len(manifest['entries']) == 11
    groups = defaultdict(list)
    for entry in manifest['entries']:
        path = ROOT / entry['formal_payload']
        assert sha(path) == entry['formal_payload_sha256']
        groups[(entry['formal_degree'], entry['radical_degree'])].append(
            (entry['name'], read(path, b'P06F14I1')))
    assert set(groups) == {(16, 11), (12, 9), (8, 7)}
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            outindex = starts[index] + j
            out = states[outindex]
            if out not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if outindex == index else 0)
            if factor:
                reverse[out].append((state, factor))
    for row in reverse.values():
        row.sort()
    results = []
    generated = []
    for inp, out in ROWS:
        values = {}
        counts = {}
        for degree, radical in sorted(groups, reverse=True):
            functional = defaultdict(int)
            for state, rf in right_q.right_charge_input(inp).items():
                for intermediate, ff in reverse[out]:
                    for mask in allowed_masks(state, intermediate, degree):
                        coefficient = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                        if coefficient:
                            functional[mask] += rf * ff * coefficient
            functional = {m: v for m, v in functional.items() if v}
            source_path = P06 / f'actual-image-curvature-fourform-grade12-h15-batch-dual-{inp}-d{degree}-input.bin'
            first_path = P06 / f'actual-image-curvature-fourform-grade12-h15-batch-dual-{inp}-d{degree}-n{radical}.bin'
            second_input = P06 / f'actual-image-curvature-fourform-grade12-h15-batch-dual-{inp}-d{degree}-second-input.bin'
            dual_path = P06 / f'actual-image-curvature-fourform-grade12-h15-batch-dual-{inp}-d{degree}-formal.bin'
            write(source_path, b'P06F14I1', functional)
            first_run = subprocess.run([str(EXE), str(source_path), str(FORWARD),
                                        str(first_path), str(radical)],
                                       check=True, capture_output=True, text=True)
            first_dual = read(first_path, b'P06F14O1')
            write(second_input, b'P06F14I1', first_dual)
            second_run = subprocess.run([str(EXE), str(second_input), str(INVERSE),
                                         str(dual_path), '-1'],
                                        check=True, capture_output=True, text=True)
            dual = read(dual_path, b'P06F14O1')
            generated.append(dual_path)
            counts[f'd{degree}n{radical}'] = {'unit_functional_support': len(functional),
                                             'first_dual_support': len(first_dual),
                                             'formal_dual_support': len(dual),
                                             'first_run': first_run.stdout.strip(),
                                             'second_run': second_run.stdout.strip()}
            for name, source in groups[(degree, radical)]:
                numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
                scale = 2 * (1 << (degree // 2))
                assert numerator % scale == 0
                values[name] = numerator // scale
        results.append({'input': inp, 'output': out,
                        'source_values': values, 'functional_counts': counts,
                        'fhat_reverse_row': [list(x) for x in reverse[out]]})
        print(inp, out, sum(v != 0 for v in values.values()), flush=True)
    paths = [MANIFEST, FORWARD, INVERSE, EXE, fock.PBW, *generated,
             *(ROOT / e['formal_payload'] for e in manifest['entries'])]
    report = {'schema': 'p06-grade12-h15-weight-compatible-batch-preflight-v1',
              'passed': True, 'source_names': [e['name'] for e in manifest['entries']],
              'rows': results,
              'method': 'Graded right-Q, archived PBW reverse left-Fhat, transpose-forward projection to N, inverse-transpose formal dual; divide by 2*2^(d/2) for common A\'.',
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'scope': 'Sixty deterministic weight-compatible raw h15 target rows only. Post-h13 source projection, ambient h14 correction and full selector remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
