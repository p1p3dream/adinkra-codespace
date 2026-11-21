#!/usr/bin/env python3
"""Certify omitted theta-eight radical grades cannot touch separator rows."""
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta8_omitted_support.json'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in (
        'theta8_preflight.json',
        'theta8_exact_separator.json',
        'theta8_two_scalar_separators.json',
    )]
    preflight, first, two = (json.loads(path.read_text()) for path in paths)
    if not all(item['passed'] for item in (preflight, first, two)):
        raise AssertionError('unpassed input')
    omitted = (0, 1, 6, 7, 8)
    counts = [preflight['theta8_source_by_radical_degree'][k]['physical_total']
              for k in omitted]
    if counts != [3, 15, 32, 15, 3] or sum(counts) != 68:
        raise AssertionError(('omitted source inventory', counts))
    row_counts = {}
    for label, separator in (
        ('first', first), ('second', two['second_separator'])
    ):
        rows = separator['rows']
        weights = separator['integer_functional']
        if len(rows) != len(weights) or any(weight == 0 for weight in weights):
            raise AssertionError('separator row contract')
        degrees = Counter((row[2] & 65535).bit_count() for row in rows)
        if set(degrees) - {2, 3, 4}:
            raise AssertionError(('unexpected target radical degree', degrees))
        row_counts[label] = dict(sorted(degrees.items()))
    # The ordinary left theta derivative deletes exactly one spinor label.
    # A deleted active label leaves the radical degree k unchanged, while a
    # deleted radical label sends it to k-1.  Neither case can send any
    # omitted source degree to a separator target degree 2, 3, or 4.
    reachable = {k: [k - 1, k] for k in omitted}
    if any({2, 3, 4}.intersection(pair) for pair in reachable.values()):
        raise AssertionError('radical-support exclusion failed')
    report = {
        'schema': 'direct-splitting-fourform330-320-theta8-omitted-support-v1',
        'passed': True,
        'omitted_source_radical_degrees': list(omitted),
        'omitted_channel_counts': counts,
        'omitted_channel_total': sum(counts),
        'separator_row_radical_degree_counts': row_counts,
        'ordinary_derivative_reachable_degrees': reachable,
        'all_omitted_channels_zero_on_both_separators': True,
        'bindings': {str(path.relative_to(ROOT)): digest(path) for path in paths},
        'boundary': 'Exact radical support only. This certifies zero response '
                    'on both selected theta-seven separator row sets for all '
                    '68 omitted theta-eight singlet channels, not zero full '
                    'projected-D image or a complete theta-eight lift.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': digest(OUT), 'omitted': sum(counts),
                      'row_degrees': row_counts}))


if __name__ == '__main__':
    main()
