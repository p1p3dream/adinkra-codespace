#!/usr/bin/env python3
"""Bound weighted Spin(9) Smith lists after reserving actual exact null pivots."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import actual_fock
from classify_frozen_g27_cartan_deficit import dimension
from seal_frozen_literal_highest import inventory
from seal_frozen_precursor_normal_spin9 import grade_chars
from seal_frozen_precursor_simple_normal_channels import strict_types
from verify_descendant_prolongation_certificate import sha


def match_lists(src, dst, count, upper):
    """Enumerate all integral capacity matchings with the requested cardinality."""
    cols = tuple(sorted((g,n) for g,n in src.items() if n))
    rows = tuple(sorted((g,n) for g,n in dst.items() if n))
    choices = tuple(tuple((i,(x-y)//4) for i,(x,_) in enumerate(cols)
                          if 0<=x-y<=4*upper and (x-y)%4==0) for y,_ in rows)
    tail_cap=[0]*(len(rows)+1)
    for i in reversed(range(len(rows))):
        tail_cap[i]=tail_cap[i+1]+rows[i][1]

    @lru_cache(None)
    def solve(i,widths,req):
        if req==0:return {(0,)*(upper+1)}
        if i==len(rows) or req>min(tail_cap[i],sum(widths)):return set()
        out=set()
        def add_row(j,allow,left,total):
            if j==len(choices[i]):
                for z in solve(i+1,tuple(left),req-sum(total)):
                    out.add(tuple(a+b for a,b in zip(z,total,strict=True)))
                return
            k,e=choices[i][j]
            lim=min(allow,left[k])
            for n in range(lim+1):
                left[k]-=n; total[e]+=n
                add_row(j+1,allow-n,left,total)
                left[k]+=n; total[e]-=n
        add_row(0,min(rows[i][1],req),list(widths),[0]*(upper+1))
        return out
    return solve(0,tuple(n for _,n in cols),count)


def verify(results,reports,ceiling=2):
    assert ceiling in (2,3)
    r=results/'physical-dual-typed-first-local-gauge-20261119'
    files=dict(types=r/'frozen-null-flat-source-all-grades-20261119'/'precursor-normal-spin9-torsion-bounds.json',
               strict_delta=r/'frozen-flat-A3-null-cartan-exact.json',
               strict=r/'frozen-strict-normal-elementary-divisors.json',
               clifford=results/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json')
    manifest,delta,strict,cl=(json.loads(f.read_text()) for f in files.values())
    assert strict['normal_exponent_two_or_higher_multiplicity']==0
    targets={tuple(x['doubled_highest_weight']): x for x in manifest['spin9_types']
             if 2<=x['exponent_ceiling']<=ceiling}
    assert len(targets)==(9 if ceiling==2 else 21)
    fock=Counter(actual_fock(cl).values())
    table=grade_chars(fock)
    st=strict_types(delta,fock)
    if ceiling==2:
        assert all(st[w]==0 for w in targets)

    bygrade=defaultdict(list)
    best=Counter()
    for path in reports:
        d=json.loads(path.read_text())
        g=d['source_grade']
        bygrade[g].append(path)
        for b in d['blocks']:
            w=tuple(b['doubled_highest_weight'])
            if w in targets:
                best[g,w]=max(best[g,w],b['joint_rank_lower_bound'])
    for g,p in bygrade.items():
        inventory(results,g,p)
    out=[]
    for w,m in sorted(targets.items()):
        A={-beta-1:s[w] for beta,(_,s,_) in table.items() if s[w]}
        B={-beta-1:t[w] for beta,(_,_,t) in table.items() if t[w]}
        g=m['generic_multiplicity']
        reserved=0
        watch=[]
        for grade in sorted(A.keys()& B.keys()):
            cap=min(A[grade],B[grade])
            lo=best[grade,w]
            assert 0<=lo<=cap
            reserved+=lo
            watch.append(dict(grade=grade,verified_unit_lower_bound=lo,unit_upper_bound=cap))
        assert reserved<=g
        residual_A={a:n-best[a,w] for a,n in A.items()}
        residual_B={b:n-best[b,w] for b,n in B.items()}
        ub=m['exponent_ceiling']
        # Source counts use the gauge quotient, so the true exponent can
        # be smaller than the original upper bound, but never larger.
        cases=match_lists(residual_A,residual_B,g-reserved,ub)
        assert cases, (w,A,B,watch,g)
        exps=sorted((z[0]+reserved,)+z[1:]+(0,)*(ceiling-ub) for z in cases)
        if st[w]:
            # The ordinary cokernel adds only simple factors to this type.
            # Its generic rank is unchanged, so those factors replace units.
            exps=sorted((z[0]-st[w],z[1]+st[w],*z[2:]) for z in exps if z[0]>=st[w])
            assert exps
        out.append(dict(doubled_highest_weight=w,generic_multiplicity=g,irrep_dimension=dimension(w),
                        quotient_source_by_grade=A,target_by_grade=B,units=watch,
                        strict_projection_simple_factors=st[w],
                        **{f"multiplicities_exponents_{'_'.join(map(str,range(ceiling+1)))}_allowed":exps},
                        multiplicities_exact=len(exps)==1))
    field=f"multiplicities_exponents_{'_'.join(map(str,range(ceiling+1)))}_allowed"
    summary={key:sum(fn(row[field])*row['irrep_dimension']*256
                     for row in out)
             for key,fn in [('q_squared_factor_lower_bound_regular_PBW',lambda x:min(u[2] for u in x)),
                            ('q_squared_factor_upper_bound_in_tested_types_regular_PBW',lambda x:max(u[2] for u in x))]}
    if ceiling==3:
        for k,label in [(2,'at_least_quadratic'),(3,'cubic')]:
            summary[f'{label}_factor_lower_bound_regular_PBW']=sum(
                min(sum(z[k:]) for z in row[field])*row['irrep_dimension']*256 for row in out)
    return dict(schema='11d-frozen-ordinary-quadratic-normal-type-check-v1',input_sha256={k:sha(v) for k,v in files.items()},
                GPU_report_sha256={f'{i}:{path.name}':sha(path) for i,path in enumerate(reports)},
                strict_projection_factors_in_tested_types=sum(st[w]*dimension(w)*256 for w in targets),types=out,
                exact_types=sum(row['multiplicities_exact'] for row in out),**summary)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('reports',nargs='+',type=Path)
    ap.add_argument('--ceiling', type=int, choices=(2,3), default=2)
    z=ap.parse_args()
    print(json.dumps(verify(z.results,z.reports,z.ceiling),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
