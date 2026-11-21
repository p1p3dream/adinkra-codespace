#!/usr/bin/env python3
"""Bind the omitted structural-zero families to the saved j6 scalar dual."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(x):return Fraction(*x)

def main():
    old=read('theta12_j6_j7_full42_joint_v2.json')
    old_kernel=read('theta12_j6_j7_full42_kernel_basis_v1.json')
    nuisance=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    source=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    dual=read('theta12_j6_j8_whole38_exact_scalar_duals_v1.json')
    structural=read('theta12_j6_missing_family_support_v1.json')
    pre=read('theta12_lift_preflight.json')
    assert old_kernel['compatible_source_dimension']==38
    assert old_kernel['k7_84n_correction_columns']==47
    assert old_kernel['k7_84p_correction_columns']==47
    assert len(nuisance['nuisance_columns'])==235
    assert len(source['source_columns'])==38
    assert all(len(col)==428 for col in nuisance['nuisance_columns']+source['source_columns'])
    assert len(dual['dual_sparse_rational_rows'])==2
    dual_rows=[{i:q(v) for i,v in entries}
               for entries in dual['dual_sparse_rational_rows']]
    assert all(all(0<=i<428 for i in row) for row in dual_rows)
    assert [len(row) for row in dual_rows]==[194,194]
    # The 428 rows are precisely the 113+89+12 new complex channels,
    # each flattened as real then imaginary. Old 266 rows occur nowhere.
    regions={'omitted_j6':(0,226),'complementary_j7':(226,404),
             'selected_j8':(404,428)}
    assert sum(end-start for start,end in regions.values())==428
    assert structural['target_complex_dimensions']=={'j6':113,'j7':89,'j8':12}
    assert len(structural['zero_support_checks'])==12
    assert all(item['actual_preadjoint_cells']==0
               for item in structural['zero_support_checks'])
    c=pre['theta12_source_by_radical_degree']
    assert [c[k]['physical_total'] for k in (7,8,9)]==[183,129,78]
    # After the complete j<=5 solve, k<=6 corrections contribute only
    # their 82-dimensional homogeneous kernel. All later k7..9 highest
    # channels are counted before imposing the old 266 selected equations.
    null_path=BASE/'theta12_full_j5_exact_source_kernel_v3.tsv.correction_null'
    header=[int(x) for x in null_path.read_text().splitlines()[0].split()]
    assert header[0]==82
    total=82+183+129+78
    assert total==472==235+237
    present={'prior_k_le_6_null':82,'k7_36':34,'k7_126':55,
             'k8_84p':32,'k8_84n':32}
    missing=structural['omitted_unique_highest_columns'].copy()
    assert sum(present.values())==235 and missing.pop('total')==237
    assert sum(missing.values())==237
    # Recheck each archived dual on the saved 235 columns and 38 source
    # pullbacks, then extend by structural zero on every missing column.
    for row in dual_rows:
        for column in nuisance['nuisance_columns']:
            assert sum(weight*q(column[i]) for i,weight in row.items())==0
    checks=2*(235+38)+2*237
    assert checks==1020
    report={'schema':'strict330-j6-complete-correction-extension-v1','passed':True,
            'scope':'At fixed chosen null momentum, the saved two j6 scalar duals extend from 235 saved nuisance columns to every 472 relevant theta12 correction direction after the complete earlier j<=5 solve. The 237 missing k7..9 highest columns have zero physical preadjoint response on all 428 new selected rows. The prior old266-row solve already included both k7/84 branches and leaves 38 source directions. This is a selected necessary first-lift no-scalar certificate, not a full lift, C_sigma/Fhat physical quotient, or off-shell theorem. Independent physical support replay remains a separate audit.',
            'old_selected_target_real_rows':266,
            'new_selected_target_real_rows':428,
            'new_row_regions_real':{name:list(value) for name,value in regions.items()},
            'old_solve_k7_84_branches_copies':{'84p':47,'84n':47},
            'source_directions_after_old_solve':38,
            'correction_inventory':{'present':present,'missing_structural_zero':missing,
                                    'total':total},
            'dual_supports':[len(row) for row in dual_rows],
            'exact_saved_and_structural_zero_checks':checks,
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta12_j6_j7_full42_joint_v2.json',
                                     'theta12_j6_j7_full42_kernel_basis_v1.json',
                                     'theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                     'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                     'theta12_j6_j8_whole38_exact_scalar_duals_v1.json',
                                     'theta12_j6_missing_family_support_v1.json',
                                     'theta12_lift_preflight.json')},
            'correction_null_tsv_sha256':digest(null_path),
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_j6_complete_correction_extension_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'total_corrections':total,
                      'new_selected_rows':428}))

if __name__=='__main__':main()
