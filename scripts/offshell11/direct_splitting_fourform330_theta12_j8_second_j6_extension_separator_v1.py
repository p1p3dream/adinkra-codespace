#!/usr/bin/env python3
"""Export the exact scalar separator in original equation coordinates."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXACT=BASE/'theta12_j8_second_j6_full_exact_compact_v1.json'
REPLAY=BASE/'theta12_j8_second_j6_full_independent_v1.json'
OUT=BASE/'theta12_j8_second_j6_extension_separator_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact=json.loads(EXACT.read_text());replay=json.loads(REPLAY.read_text())
    assert exact['passed'] and replay['passed'] and replay['all_columns_exact_equal']
    selected=exact['selected_first_lift_row_ids']
    assert len(selected)==2566 and len(set(selected))==2566
    first={};second={}
    for row,n,d in exact['scalar_row_identity']['terms']:
        value=Fraction(n,d)
        if row<2566:
            original=selected[row]
            assert original not in first
            first[original]=value
        else:
            original=row-2566
            assert original not in second
            second[original]=value
    assert len(first)==1224 and len(second)==135
    assert sum(i<272 for i in second)==43 and sum(i>=272 for i in second)==92
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-extension-separator-v1',
            'passed':True,'first_lift_row_count':6100,
            'second_order_grade_six_real_row_count':660,
            'scalar_coordinate':'theta10-radical-grade-eight-real-scalar',
            'first_lift_weights':[[i,v.numerator,v.denominator]
                                  for i,v in sorted(first.items())],
            'second_order_grade_six_weights':[[i,v.numerator,v.denominator]
                                              for i,v in sorted(second.items())],
            'existing_columns_annihilated':2928,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (EXACT,REPLAY,Path(__file__))},
            'screen_rule':'For a proposed new column, evaluate scalar_reading minus the weighted first-lift and second-order images. Zero on every added column preserves this no-scalar identity. A nonzero value only escapes this one identity; it does not construct a solution.',
            'boundary':'Exact extension screen for the same regular fixed-null strict-parent equation presentation. Changed equations, gauge equivalences or momentum categories require a new typed comparison.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'first_weights':len(first),'second_weights':len(second)}))


if __name__=='__main__':main()
