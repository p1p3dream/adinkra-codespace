#!/usr/bin/env python3
"""Compare exact normal factors to the same-column physical null character."""
import argparse
from collections import Counter
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import S,V,ZERO,actual_fock,exterior,prodchar,symmetric
from classify_frozen_g27_cartan_deficit import dimension
from frozen_spin9_extremal import hw_mults
from verify_descendant_prolongation_certificate import sha


def verify(clifford, component, higher):
    data=json.loads(clifford.read_text())
    charts=json.loads(component.read_text())
    null=next(x for x in charts['chart_checks'] if x['p_squared']==0)
    assert null['ordinary_euler_kernel_mod_gauge']==[44,84,128]
    v,s=Counter(V),Counter(S)
    physical={
        'Einstein':symmetric(V,2)-Counter({ZERO:1}),
        'three_form':exterior(V,3),
        'Rarita':prodchar(v,s)-s,
    }
    assert [x.total() for x in physical.values()]==[44,84,128]
    fock=Counter(actual_fock(data).values())
    assert fock.total()==256
    def check_sum(char):
        return max(sum(sorted(map(abs,w),reverse=True)[:2]) for w in char)
    pol={k:check_sum(c) for k,c in physical.items()}
    assert set(pol.values())=={4} and check_sum(fock)==4
    out={k:Counter(hw_mults(prodchar(c,fock))) for k,c in physical.items()}
    for k,c in out.items():
        assert sum(dimension(w)*n for w,n in c.items())==physical[k].total()*256
    full=sum(out.values(),Counter())
    normal=json.loads(higher.read_text())
    key=next(k for k in normal['types'][0] if k.startswith('multiplicities_exponents_'))
    separated=[]
    for row in normal['types']:
        w=tuple(row['doubled_highest_weight'])
        assert row['irrep_dimension']==dimension(w)
        assert w[0]+w[1]>8 and not full[w]
        b=min(sum(t[2:]) for t in row[key])
        if not b:continue
        separated.append(dict(weight=w,minimum_higher_factors=b,physical_multiplicity=0,
                              regular_PBW_factor_count=b*dimension(w)*256))
    assert separated
    return dict(schema='11d-normal-higher-types-physical-null-character-gap-v2',
                input_sha256={p.name:sha(p) for p in (clifford,component,higher)},
                independent_null_polarization_dimensions=[44,84,128],
                active_fock_dimension=256,
                ambient_Euler_slot_dimension_on_one_active_column=sum(dimension(w)*n for w,n in full.items()),
                ambient_Euler_slot_type_count=len(full),max_doubled_sum_first_two_at_one_active_column=8,
                ambient_Euler_slot_types=[dict(weight=w,multiplicity=n,sector_multiplicities={k:c[w] for k,c in out.items()})
                                          for w,n in sorted(full.items())],
                tested_normal_types_all_absent_from_ambient_Euler_slot_character=len(normal['types']),
                separated_types=separated,
                separated_higher_normal_factors_regular_PBW_lower_bound=sum(
                    r['regular_PBW_factor_count'] for r in separated),
                scope='Compare on one minimal active Clifford column to Euler-compatible slots in the radical socle, before imposing the coupled superfield equations. This upper-bound character is not the selected physical solution character.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('clifford','component','higher'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    print(json.dumps(verify(a.clifford,a.component,a.higher),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
