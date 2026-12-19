#!/usr/bin/env python3
"""Exact lower-grade Smith profile intervals from literal finite-field witnesses."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from collections import Counter

import numpy as np

from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_null_right_charge_bridges import rref
from verify_descendant_prolongation_certificate import sha


def read(p):
    return json.loads(p.read_bytes())


def degrees(k):
    return {int(i):v for i,v in k.items()}


def merge_extent(old, value):
    if old is None:
        return value,value
    lo,hi=old
    return min(lo,value),max(hi,value)


def profiles(source, target, lower, exact, total, congruence):
    """Group every admissible residue profile by rank, recording exact extrema."""
    gh=[g for g,v in sorted(source.items()) if v and g%4==congruence]
    gr=[g for g,v in sorted(target.items(),reverse=True) if v and g%4==congruence]
    cols=[source[g] for g in gh]
    keys=[(r,h) for r in gr for h in gh if r<=h]
    assert all(r%4==h%4 for r,h in keys)
    cells={}
    counts=[0]*len(gh)
    fact=[0]*((max((h-r for r,h in keys),default=0)//4)+1)
    out={}
    floors=[0]+[n for (r,h),n in lower.items() if r%4==h%4==congruence]
    min_rank=max(floors)

    def visit_row(i, rank):
        if rank>total:
            return
        if i==len(gr):
            if rank<min_rank:
                return
            y=out.setdefault(rank,{'count':0,'tile_ranges':{},'histograms':set()})
            y['count']+=1
            y['histograms'].add(tuple(fact))
            for k,v in cells.items():
                y['tile_ranges'][k]=merge_extent(y['tile_ranges'].get(k),v)
            return
        r=gr[i]
        H=[j for j,h in enumerate(gh) if h>=r]

        def allocate(k,left,used):
            if k==len(H):
                if all(sum(counts[j] for j,x in enumerate(gh) if x<=h)>=n for h,n in tests[r]):
                    visit_row(i+1,rank+used)
                return
            j=H[k];h=gh[j];key=r,h;exponent=(h-r)//4
            cap=min(left,cols[j]-counts[j])
            if key in exact:
                n=exact[key]
                L=range(n,n+1) if n<=cap else ()
            else:
                L=range(cap+1)
            for n in L:
                counts[j]+=n;cells[key]=n;fact[exponent]+=n
                allocate(k+1,left-n,used+n)
                counts[j]-=n;fact[exponent]-=n
            cells.pop(key,None)

        allocate(0,target[r],0)

    # All tested row and column cutoffs may include zero boundary grades.
    # Move each row cut to the smallest supported row at or above it.
    tests={r:[] for r in gr}
    for (r,h),v in lower.items():
        if r%4!=congruence or h%4!=congruence:
            continue
        R=[g for g in gr if g>=r]
        if R:
            tests[min(R)].append((h,v))
        else:
            assert v==0
    assert all(n==0 or (r,h) in keys for (r,h),n in exact.items() if r%4==h%4==congruence)
    visit_row(0,0)
    assert out
    return out


def padded_sum(a,b):
    n=max(len(a),len(b))
    return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n))


def exact_from_profiles(source,target,lower,exact,total):
    rs=[profiles(source,target,lower,exact,total,i) for i in (1,3)]
    paired=[(r,total-r) for r in rs[0] if total-r in rs[1]]
    assert paired,'rank evidence and structural limits are inconsistent'
    hist=set()
    tiles={}
    n=0
    for p,q in paired:
        a,b=rs[0][p],rs[1][q]
        n+=a['count']*b['count']
        hist.update(padded_sum(x,y) for x,y in product(a['histograms'],b['histograms']))
        for k,v in (a['tile_ranges']|b['tile_ranges']).items():
            tiles[k]=merge_extent(merge_extent(tiles.get(k),v[0]),v[1])
    return dict(number_of_profiles_compatible_with_proved_bounds=n,
                allowed_residue_rank_pairs=sorted(paired),
                allowed_factor_histograms=sorted(hist),factor_histogram_exact=len(hist)==1,
                tile_intervals={f'{g},{h}':v for (g,h),v in sorted(tiles.items())})


def certify_prefixes(where, w, fixture_hashes, projector_hash):
    path=where/'receipt.json'; raw=where/'blocks.npz'
    report=read(path)
    assert tuple(report['doubled_weight'])==w and report['blocks_sha256']==sha(raw)
    assert report['input_sha256']==fixture_hashes
    grades=sorted(map(int,report['target_rows_by_grade']),reverse=True)
    assert len({g%4 for g in grades})==1
    p=report['prime']
    assert p==257
    mins={}; evidence={}
    with np.load(raw,allow_pickle=False) as A:
        P={}
        for g in grades:
            key=str(g);shape=report['target_rows_by_grade'][key]
            parts=[A[f'projected_{g}_{h}'] for h in grades]
            rows=[A[f'raw_{g}_{h}'] for h in grades]
            for h,B,C in zip(grades,parts,rows,strict=True):
                assert B.shape==C.shape==(shape,sum(report['source_columns_by_grade_and_boost'][str(h)]))
                assert g<=h or (not B.any() and not C.any())
                P[g,h]=B
            if sum(x.size for x in parts):
                dev=report['exact_device_projections'][key]
                f=where/f'gpu-row-{g}'
                assert dev==read(f/'receipt.json')
                assert dev['device']['simple_raising_residual']==0 and dev['verified_CPU_columns']
                for item,H,attr in (('input.bin',rows,'input_sha256'),('projected.bin',parts,'projected_sha256')):
                    b=np.concatenate(H,axis=1).astype('<u2').tobytes()
                    assert sha256(b).hexdigest()==dev[attr]==sha(f/item)
                assert sha(f/'plan.bin')==dev['plan_sha256']
        for t,h in product(grades,repeat=2):
            B=np.block([[P[g,k] for k in grades if k<=h] for g in grades if g>=t])
            _,j=rref(B,p)
            z=len(j)
            assert z==report['rank_lower_bounds_by_receiving_and_source_grade'][f'{t},{h}']
            mins[t,h]=z
            if z:
                _,i=rref(B[:,j].T,p)
                d=det_mod(B[np.ix_(i,j)],p)
                assert len(i)==z and d
                evidence[f'{t},{h}']={'rows':i,'columns':j,'minor_determinant_mod_257':d}
    return mins,dict(receipt_sha256=sha(path),compressed_matrices_sha256=sha(raw),
                     projector_sha256=projector_hash,verified_minors=evidence)


def seal(root, where, weight=None, derive_character=False):
    a=root/'physical-dual-typed-first-local-gauge-20261119'
    z=a/'frozen-null-flat-source-all-grades-20261119'
    b=root/'physical-fk-pure-primitive-source-20261119'
    files={'grade11':z/'precursor-quadratic-channels'/'grade11-probes'/'sealed.json',
           'generic':z/'precursor-normal-spin9-torsion-bounds.json',
           'grade13':a/'frozen-null-g13-literal-normal-tiles-20261119'/'structural-positive-row-sealed.json',
           'clifford':b/'null-clifford-section-complete-fixture.json',
           'metric':b/'null-metric-clifford-fixture.json','A3':b/'strict-A3-formal-plan.bin',
           'device_receipt':where/'device-sha256.txt'}
    if derive_character:
        from check_frozen_g27_cartan_rank_dimensions import actual_fock
        from seal_frozen_precursor_normal_spin9 import grade_chars
        from seal_frozen_precursor_simple_normal_channels import strict_types
        files['strict_delta']=a/'frozen-flat-A3-null-cartan-exact.json'
        files['strict']=a/'frozen-strict-normal-elementary-divisors.json'
        files['strict_smooth_split']=z/'sealed.json'
        assert read(files['strict'])['normal_exponent_two_or_higher_multiplicity']==0
        assert read(files['strict_smooth_split'])['strict_null_flat_matter_entirely_reached']
        F=Counter(actual_fock(read(files['clifford'])).values())
        grade_table=grade_chars(F)
        strict=strict_types(read(files['strict_delta']),F)
    h={k:sha(p) for k,p in files.items()}
    hs=files['device_receipt'].read_text().splitlines()
    assert len(hs)==2 and hs[1].split()[1]=='projector257'
    projector_hash=hs[1].split()[0]
    assert all(len(v.split()[0])==64 for v in hs)
    device_src=Path(__file__).resolve().parents[2]/'cuda'/'fk_spin9_extremal_projection.cu'
    assert hs[0].split()==[sha(device_src),device_src.name]
    G={tuple(x['doubled_highest_weight']):x for x in read(files['generic'])['spin9_types']}
    grade13={tuple(x['doubled_highest_weight']):x for x in read(files['grade13'])['rows']}
    C={tuple(x['doubled_highest_weight']):x for x in read(files['grade11'])['types']}
    result=[]
    weights=[tuple(w) for w in weight] if weight else [(7,7,7,3),(7,7,7,1),(9,7,5,1),(12,4,2,2)]
    assert len(set(weights))==len(weights)
    for w in weights:
        j=G[w]
        if derive_character:
            src={-b-1:s[w] for b,(_,s,_) in grade_table.items() if s[w]}
            dst={-b-1:t[w] for b,(_,_,t) in grade_table.items() if t[w]}
            s=dict(irrep_dimension=j['irrep_dimension'],generic_multiplicity=j['generic_multiplicity'],
                   quotient_source_by_grade=src,target_by_grade=dst,strict_projection_simple_factors=strict[w],
                   units=C.get(w,{}).get('units',[]))
        else:
            s=C[w]
        assert all(j[k]==s[k] for k in ('irrep_dimension','generic_multiplicity'))
        S,T=degrees(s['quotient_source_by_grade']),degrees(s['target_by_grade'])
        assert all(g%2 for g in S|T)
        assert max(S)<=25 and min(T)>=5
        exact={}
        for u in s['units']:
            g=u['grade']
            assert u['unit_upper_bound']==min(S.get(g,0),T.get(g,0))
            if u['verified_unit_lower_bound']==u['unit_upper_bound']:
                exact[g,g]=u['unit_upper_bound']
        if w in grade13:
            u=grade13[w]
            assert u['unit_multiplicity']==min(S.get(13,0),T.get(13,0))
            assert u['higher_order_multiplicity']==0
            exact[13,13]=u['unit_multiplicity']
            for g,n in S.items():
                if g>=17 and g%4==1:
                    exact[13,g]=u['first_order_multiplicity'] if g==17 else 0
        lower={}
        receipts={}
        for residue in (1,3):
            dr=where/f'r{residue}'/('w-'+'_'.join(map(str,w)))
            p,e=certify_prefixes(dr,w,{k:h[k] for k in ('clifford','metric','A3')},projector_hash)
            assert all(x%4==y%4==residue for x,y in p)
            assert {g for g in S|T if g%4==residue} <= {g for g,k in p}
            for k,v in p.items():
                assert k not in lower
                lower[k]=v
            receipts[residue]=e
        for g,n in T.items():
            if S.get(g) and lower.get((g,g))==min(S[g],n):
                exact[g,g]=lower[g,g]
        ans=exact_from_profiles(S,T,lower,exact,j['generic_multiplicity'])
        e=j['exponent_ceiling']
        assert all(not any(x[e+1:]) for x in ans['allowed_factor_histograms'])
        scale=256*j['irrep_dimension']
        new={}
        n=s['strict_projection_simple_factors']
        if not derive_character:
            assert not n
        else:
            def convert(x):
                x=(*x,*([0]*max(0,2-len(x))))
                return (x[0]-n,x[1]+n,*x[2:])
            choices=sorted({convert(x) for x in ans['allowed_factor_histograms'] if x[0]>=n})
            assert choices
            new=dict(strict_projection_simple_factors=n,allowed_ordinary_factor_histograms=choices,
                     ordinary_factor_histogram_exact=len(choices)==1)
        result.append(dict(doubled_highest_weight=w, independent_source_capacities=S,
                           independent_target_capacities=T, exact_generic_rank=j['generic_multiplicity'],
                           exact_prior_tiles={f'{g},{k}':v for (g,k),v in sorted(exact.items())},
                           finite_field_prefix_rank_lower_bounds={f'{g},{k}':v for (g,k),v in sorted(lower.items())},
                           finite_field_receipts=receipts, regular_PBW_multiplicity_scale=scale, **ans, **new))
    scope='Exactly the four named Spin(9) types of the frozen literal precursor. Strict projection simple-factor contribution is zero in these types.'
    if weight:
        scope='Exactly the selected Spin(9) types of the frozen literal precursor. Strict projection simple-factor contribution is zero in these types.'
    if derive_character:
        scope='Exactly the selected Spin(9) types, with separate literal precursor and full ordinary histograms.'
    return dict(schema='11d-frozen-lower-weighted-normal-profiles-v1',input_sha256=h,types=result,
                scope=scope,
                modular_deficiency_never_used_as_characteristic_zero_upper_bound=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    a.add_argument('where',type=Path)
    a.add_argument('--weight',type=int,nargs=4,action='append')
    a.add_argument('--derive-character',action='store_true')
    print(json.dumps(seal(**vars(a.parse_args())),indent=2,sort_keys=True))
