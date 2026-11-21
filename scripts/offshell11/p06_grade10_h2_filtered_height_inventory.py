#!/usr/bin/env python3
"""Refine grade10 generic h2 bounds using exact s-dressed grade14 jets."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
HOM = P06 / 'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
G14 = P06 / 'actual-image-curvature-fourform-grade14-first-hook-common-jets.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-h2-filtered-height-inventory.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    hom, g14 = json.loads(HOM.read_text()), json.loads(G14.read_text())
    assert hom['passed'] and g14['passed']
    possible_h2 = [row for row in hom['complete_irrep_rows']
                   if row['first_height_lower_bound'] == 2]
    assert sum(row['hom_multiplicity'] for row in possible_h2) == 7
    dressed = [row for row in possible_h2 if row['momentum_degree'] == 6
               and row['s_power'] == 1]
    primitive = [row for row in possible_h2 if row['momentum_degree'] == 5
                 and row['s_power'] == 0]
    assert [(x['irrep'], x['hom_multiplicity']) for x in primitive] == [
        ('30010', 2), ('40100', 1)]
    assert [(x['irrep'], x['hom_multiplicity']) for x in dressed] == [
        ('20010', 3), ('30100', 1)]
    entries = []
    for item in g14['entries']:
        if item['name'].startswith('q4-theta22-20010-copy') or item['name'] == 'q4-theta22-30100':
            assert item['lowest_height'] == 2
            block = next(block for block in item['blocks'] if block['height'] == 2)
            assert block['N'] == 2 and block['s_order'] == 0
            path = ROOT / block['payload']
            assert sha(path) == block['payload_sha256']
            entries.append({'grade14_source': item['name'],
                            'grade10_s_dressed_first_height': 4,
                            'grade10_first_radical_degree': 2,
                            'reused_split_payload': block['payload'],
                            'reused_split_sha256': block['payload_sha256'],
                            'split_terms': block['terms']})
    assert len(entries) == 4
    report = {
        'schema': 'p06-grade10-h2-filtered-height-inventory-v1',
        'passed': True,
        'generic_h2_lower_bound_channels': 7,
        's_dressed_channels_with_actual_first_height_h4': entries,
        'remaining_possible_h2_primitive_channels': primitive,
        'remaining_possible_h2_multiplicity': 3,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (HOM, G14)},
        'scope': ('Exact height refinement for the four s-dressed q6 theta22 '
                  'channels: their first actual jet is h4, not the generic '
                  'h2 lower bound. The three primitive q5 theta20 channels '
                  'remain possible h2 sources and require exact typed '
                  'filtered jets. This is source-height bookkeeping, not '
                  'C_sigma or selector inference.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(entries), report['remaining_possible_h2_multiplicity'])


if __name__ == '__main__':
    main()
