#!/usr/bin/env python3
"""Three-row necessary h2 gate for primitive grade10 q5 channels."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
INVENTORY = P06 / 'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
HEIGHT = P06 / 'actual-image-curvature-fourform-grade10-h2-filtered-height-inventory.json'
H0 = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-selector-gate.json'
JETS = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-dual-target-preflight.json'
N1_FIRST = P06 / 'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json'
N1_OTHER = P06 / 'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-three-hook-necessary-gate.json'
SELECTED = ((54817,26898),(6169,5739),(32389,28566))
EXPECTED = ((101376000,0,32313600),
            (14256000,-4752000,5385600),
            (-121968000,-22176000,-50265600))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(rows: tuple[tuple[int,...],...]) -> int:
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def main() -> None:
    inv, height, h0, jets, target, first, other = [json.loads(p.read_text())
        for p in (INVENTORY, HEIGHT, H0, JETS, TARGET, N1_FIRST, N1_OTHER)]
    assert all(x['passed'] for x in (inv,height,h0,jets,target,first,other))
    assert inv['source_dimension'] == 38
    assert height['remaining_possible_h2_multiplicity'] == 3
    assert len(height['s_dressed_channels_with_actual_first_height_h4']) == 4
    names = [entry['name'] for entry in jets['entries']]
    assert names == target['source_names'] and len(names) == 3
    rows = []
    for inp,out in SELECTED:
        entry = next(r for r in target['rows']
                     if (r['input'],r['output']) == (inp,out))
        rows.append(tuple(entry['source_values'][name] for name in names))
    rows = tuple(rows)
    assert rows == EXPECTED
    determinant = det3(rows)
    assert determinant == 7377973508505600000000
    sectors = ('44x44','44x84','84x44','84x84','128x128')
    first_entries = [e for e in first['entries']
                     if e.get('unit_input')==54817 and e.get('unit_output')==26898
                     and 'sector' in e]
    assert tuple(e['sector'] for e in first_entries) == sectors
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in first_entries] == [24,63,63,135,351]
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in first_entries)
    other_rows = [next(r for r in other['rows']
                       if (r['input'],r['output'])==pair)
                  for pair in SELECTED[1:]]
    assert all(r['raw_weight_counts']==[24,63,63,135,351]
               for r in other_rows)
    report = {
        'schema':'p06-grade10-q5-h2-three-hook-necessary-gate-v1',
        'passed':True,
        'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
        'source_names':names,
        'selected_rows':[{'input':pair[0],'output':pair[1],
                          'three_source_target_values':list(row),
                          'ambient_N1_raw_type768_weight_columns_zero':636}
                         for pair,row in zip(SELECTED,rows)],
        'raw_target_determinant':determinant,
        'ambient_h1_correction':'N1,j0 only; all 636 raw type768 weight columns vanish on each selected Fhat row. This is stronger than restricting to C_sigma or traceless highest sources.',
        'necessary_coefficient_conclusion':'Given the prior h0 q6 coefficient zero, all three primitive q5 theta20 h2 coefficients must vanish in any selector-compatible grade10 source on this common parameter.',
        'no_C_kernel_dimension_claim':True,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (INVENTORY,HEIGHT,H0,JETS,TARGET,N1_FIRST,N1_OTHER)},
        'scope':'Three primitive q5 theta20 coefficient eliminations at height2 only. Other grade10 channels, complete C_sigma kernel, later heights, mixed grades and off-shell conclusions remain open.',
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant)


if __name__=='__main__':main()
