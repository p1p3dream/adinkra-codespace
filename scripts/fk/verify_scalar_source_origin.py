#!/usr/bin/env python3
"""Replay the published scalar-gauge multipliers without using the construction solve."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from certify_scalar_source_origin import ONE, add, inverse, mul, neg, parse, plus, times


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('translation','gauges','certificate'):
        ap.add_argument(name,type=Path)
    ap.add_argument('--stage',type=Path)
    ap.add_argument('--gpu',type=Path)
    ap.add_argument('--mutate-vector',action='store_true')
    args=ap.parse_args()
    C=json.loads(args.certificate.read_bytes())
    assert C['schema']=='11d-exact-scalar-source-origin-presentation-v1'
    assert all(C['inputs_sha256'][p.name]==file_hash(p) for p in (args.translation,args.gauges))
    native=json.loads(args.gauges.read_bytes())['columns']
    assert [[q['degree'],q['cartesian_axes']] for q in native]==C['literal_gauge_column_layout']
    B={}
    for v,a,b,*z in json.loads(args.translation.read_bytes())['corrected_table_rows_w_a_b_real_num_den_imag_num_den']:
        B.setdefault((a,b),{})[v]=times(parse(z),F(1,2))
    assert all(B[b,a]==x for (a,b),x in B.items())
    for j,lin in enumerate(C['cubic_exact_left_inverse']):
        observed={}
        for t,z in lin:
            z=parse(z)
            for a in set(t):
                s=list(t);s.remove(a)
                for w,c in B.get(tuple(s),{}).items():
                    add(observed,32*w+a,times(mul(c,z),1 if s[0]==s[1] else 2))
        assert observed=={j:ONE}
    assert len(C['cubic_exact_left_inverse'])==352
    forms=[]
    for c in native:
        x={}
        for a,b,z in c['symmetric_charge_normalized_entries']:
            x[a,b]=x[b,a]=parse(z)
        forms.append(x)
    v=[i for i,q in enumerate(native) if q['degree']==1]
    assert len(v)==11
    inv=inverse([[parse(native[j]['scalar_p_coefficients_in_B5_chart'][a]) for j in v]
                 for a in range(11)])
    G=[]
    for i in range(11):
        row={}
        for j,q in enumerate(v):
            for key,c in forms[q].items():
                add(row,key,mul(inv[j][i],c))
        G.append(row)

    @lru_cache(None)
    def pbw(word):
        # Visit the rightmost offending pair for this replay.
        for i in reversed(range(len(word)-1)):
            a,b=word[i:i+2]
            if a<b:
                continue
            rest=word[:i]+word[i+2:]
            if a==b:
                return {(p,rest):v for p,v in B.get((a,a),{}).items()}
            old={(p,k):neg(z) for (p,k),z in pbw(word[:i]+(b,a)+word[i+2:]).items()}
            for p,z in B.get((a,b),{}).items():
                add(old,(p,rest),times(z,2))
            return old
        return {(-1,word):ONE}

    for i,(entry,axes) in enumerate(zip(C['transverse_vector_PBW_redundancies'],combinations(range(11),2),strict=True)):
        u,v=axes
        assert entry['axes']==[u,v]
        observed={}
        for k,(g,p,w,coef) in enumerate(entry['literal_form_multipliers']):
            assert native[g]['degree'] in (2,5)
            assert (p==-1 and len(w)==2) or (0<=p<11 and not w)
            coef=parse(coef)
            if args.mutate_vector and i==k==0:
                coef=plus(coef,ONE)
            for (a,b),z in forms[g].items():
                m=mul(coef,z)
                if p>=0:
                    add(observed,(a,p,(b,)),m)
                else:
                    for (q,s),t in pbw((b,*w)).items():
                        add(observed,(a,q,s),mul(t,m))
        want={(a,v,(b,)):z for (a,b),z in G[u].items()}
        want.update({(a,u,(b,)):neg(z) for (a,b),z in G[v].items()})
        assert observed==want, f'changed PBW vector-gauge identity for axes {axes}'
        assert len(observed)==entry['verified_nonzero_PBW_cells']
    out={'verified_cubic_inverse_columns':352,'verified_transverse_vector_redundancies':55,
         'algebraic_certificate_sha256':file_hash(args.certificate)}
    assert (args.stage is None)==(args.gpu is None)
    if args.stage:
        stage=json.loads(args.stage.read_bytes())
        gpu=json.loads(args.gpu.read_bytes())
        assert stage['prime']==gpu['prime']==257 and stage['inputs']==gpu['inputs']
        assert stage['inputs']=={'translation':file_hash(args.translation),
                                'actual_literal_gauge_matrices':file_hash(args.gauges)}
        assert len(stage['blocks'])==len(gpu['blocks'])==96
        r=Counter();d=Counter();row=Counter();gauges=Counter()
        for s,t in zip(stage['blocks'],gpu['blocks'],strict=True):
            assert all(s[k]==t[k] for k in ('doubled_weight','rank_lower_bound','projection_rows',
                                            'source_columns','residue_matrix_sha256'))
            assert t['packed_sha256']==s['residue_matrix_sha256']
            assert len(t['gpu'])==1 and t['gpu'][0]['rank']==s['rank_lower_bound']
            g=s['exterior_plus_PBW_total_grade']
            r[g]+=s['rank_lower_bound']
            d[g]+=s['specialization_defect_dimension']
            row[g]+=s['projection_rows']
            gauges[g]+=s['source_columns']
        assert r=={2:517,3:10912,4:128502} and d=={2:11,3:0,4:66}
        out['GPU_rank_by_degree']=dict(r)
        out['source_shift_PBW_dimension_by_degree']=dict(row)
        out['gauge_parameters_PBW_dimension_by_degree']=dict(gauges)
        out['specialization_defect_by_degree']=dict(d)
        out['GPU_receipt_sha256']=file_hash(args.gpu)
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
