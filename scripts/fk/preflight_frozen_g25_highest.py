#!/usr/bin/env python3
"""Exact source/target multiplicities for the grade-25 highest-weight rank plan."""
import argparse
from collections import Counter
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import actual_fock,exterior,orbit,prodchar,S,symmetric,V
from frozen_spin9_extremal import hw_mults
from classify_frozen_g27_cartan_deficit import dimension
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def inventory(cl,A,grade=25):
    assert grade in (23,25)
    k=(25-grade)//2
    f=Counter(actual_fock(cl).values())
    dz=next(q for q in A['degrees'] if q['exterior_degree']==13-k)
    assert dz['rank_exact']
    U=Counter({w:q['ranks'][0] for q in dz['dominant_blocks'] for w in orbit(q['Cartan_weight_doubled'])})
    assert U.total()==(15232,61516)[k]
    head0=prodchar(symmetric(V,2),exterior(S,3+k))+prodchar(exterior(V,2),exterior(S,1+k))
    tb0=prodchar(exterior(V,3)+Counter(V),exterior(S,2+k))
    sb0=prodchar(prodchar(Counter(V),Counter(S)),exterior(S,4+k))
    sh0=prodchar(Counter(S),exterior(S,5+k))
    head,tb,u,s1,s3=[prodchar(k,f) for k in (head0,tb0,U,sb0,sh0)]
    ambient=head+tb+u
    hw=[hw_mults(k) for k in (head,tb,u,s1,s3)]
    rows=[]
    for w in sorted(ambient):
        if not w[0]>=w[1]>=w[2]>=w[3]>=0:continue
        m,t,uc,c1,c3=[k.get(w,0) for k in hw]
        rows.append({'doubled_highest_weight':w,'irrep_dimension':dimension(w),
                      'Cartan_target_weight_dimension':ambient[w],
                      'Cartan_H1_H3_source_dimensions':[s1[w],s3[w]],
                      'highest_weight_target_multiplicities':{'head':m,'T_b':t,'U':uc},
                      'highest_weight_source_multiplicties':[c1,c3],
                      'highest_weight_joint_target_ceiling':m+t+uc})
    assert sum(x['irrep_dimension']*x['highest_weight_joint_target_ceiling'] for x in rows)==ambient.total()
    low=(exterior(S,1+k).total()+9*exterior(S,2+k).total())*256
    total=ambient.total()+low
    assert total==(13635584,52473856)[k]
    return rows,total


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('clifford','radical_target_ranks','output'):p.add_argument(name,type=Path)
    p.add_argument('--grade',type=int,choices=(23,25),default=25)
    a=p.parse_args()
    cl,d=(json.loads(x.read_bytes()) for x in (a.clifford,a.radical_target_ranks))
    rows,total=inventory(cl,d,a.grade)
    o={'schema':'11d-frozen-null-exact-highest-weight-size-plan-v2',
       'source_grade':a.grade,'inputs':{'clifford':sha(a.clifford),'target_radical_ranks':sha(a.radical_target_ranks)},
       'full_ordinary_curvature_rank_ceiling':total,'blocks':rows,'scope':'Exact character multiplicities, not actual operator rank.'}
    publish(a.output,o)
    print(total,len(rows),max(r['highest_weight_joint_target_ceiling'] for r in rows))


if __name__=='__main__':
    main()
