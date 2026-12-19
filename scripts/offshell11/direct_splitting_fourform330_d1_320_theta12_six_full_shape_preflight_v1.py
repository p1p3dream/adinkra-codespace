#!/usr/bin/env python3
"""Cheap frozen-matrix shape and zero-padding preflight."""

from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
def read(name):
    x=json.loads((BASE/name).read_text());assert x['passed'],name
    return x
def digest(path):return sha256(path.read_bytes()).hexdigest()

def main():
    old=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    high=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    source=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    assert len(old['nuisance_columns'])==235
    assert all(len(col)==428 for col in old['nuisance_columns'])
    assert len(high['highgrade_column_rows'])==119
    assert all(len(col)==584 for col in high['highgrade_column_rows'])
    assert len(source['source_columns'])==38
    assert all(len(col)==428 for col in source['source_columns'])
    assert len(high['highgrade_source_labels'])==119
    # The appended full j7/j8 pair has 178+116 complex channels.
    append=2*(178+116)
    assert append==588
    combined=428+append+2*(60+18)
    assert combined==1172
    old_pad=[0]*156
    assert len(old['nuisance_columns'][0]+[0]*append+old_pad)==combined
    assert len(high['highgrade_column_rows'][0][:428]+[0]*append+
               high['highgrade_column_rows'][0][428:])==combined
    out={'schema':'strict330-six-full-j7-j10-shape-preflight-v1','passed':True,
         'old_correction_columns':235,'high_correction_columns':119,
         'source_directions':38,'old_rows':428,'full_j7_j8_added_rows':append,
         'highgrade_rows':156,'combined_rows':combined,
         'old_correction_highgrade_padding':'156 explicit rational zeros',
         'bindings':{name:digest(BASE/name) for name in
                     ('theta12_j6_j8_fixed2_joint_matrix_v1.json',
                      'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                      'theta12_j6_j8_whole38_joint_matrix_v1.json')},
         'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_six_full_j7_j10_shape_preflight_v1.json'
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'rows':combined}))

if __name__=='__main__':main()
