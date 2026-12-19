#!/usr/bin/env python3
"""Audit the mixed-support constant continuation using only stored data."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('base','pricing','carry','new'):
        p.add_argument(k,type=Path)
    p.add_argument('--native-resume',action='store_true')
    p.add_argument('--site40-resume',action='store_true')
    p.add_argument('--site68-resume',action='store_true')
    p.add_argument('--site37-resume',action='store_true')
    p.add_argument('--site79-resume',action='store_true')
    p.add_argument('--with-singletons',action='store_true')
    p.add_argument('--singleton-resume',action='store_true')
    p.add_argument('--singleton-site96',action='store_true')
    p.add_argument('--singleton-site102',action='store_true')
    p.add_argument('--singleton-site111',action='store_true')
    p.add_argument('--final-three',action='store_true')
    a=p.parse_args()
    raw0,raw1,raw2,raw3=[f.read_bytes() for f in (a.base,a.pricing,a.carry,a.new)]
    b,price,c,d=map(json.loads,(raw0,raw1,raw2,raw3))
    assert d['base_receipt']==sha256(raw0).hexdigest()
    assert d['pricing_receipt']==sha256(raw1).hexdigest()
    assert d['carry_receipt']==sha256(raw2).hexdigest()
    modes=dict(native_resume=53,site40_resume=61,site68_resume=69,site37_resume=75,
               site79_resume=82,with_singletons=85,singleton_resume=94,singleton_site96=99,
               singleton_site102=105,singleton_site111=113,final_three=119)
    sizes=[n for k,n in modes.items() if getattr(a,k)]
    assert len(sizes)<=1
    prefix_size=sizes[0] if sizes else 43
    prefix_rank=prefix_size-1
    assert len(c['rows'])==prefix_size and c['rows']==d['rows'][:prefix_size]
    assert d['column_ids']==c['column_ids']==price['column_ids']==b['column_ids']
    prior=d.get('setup_stop')
    while prior:
        raw=a.new.with_name(prior['file']).read_bytes()
        assert sha256(raw).hexdigest()==prior['sha256']
        s=json.loads(raw)
        assert s['rows']==c['rows'] and not s['complete_artifacts']
        assert s['metered_total']==prior['charged_work']
        prior=s.get('setup_stop')
    assert d['metered_total']<=15_000_000
    ids=list(map(tuple,d['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    physical_singleton=a.singleton_site96 or a.singleton_site102
    singletons=a.with_singletons or a.singleton_resume or physical_singleton or a.singleton_site111 or a.final_three
    if a.final_three:
        plan=[(None,i) for i,site in d['final_three_plan']]
        assert not c['remaining_singleton_sites']
        chart=b['target_evaluation_sites']
        table=b['target_evaluation_matrix']
        assert len(chart)==len(table)==rank([list(map(F,row)) for row in table])==16
        assert len({(r,u,tuple(m)) for r,u,m in chart})==16
        assert d['final_three_plan']==[[i,[5,*chart[i]]] for i in (13,14,15)]
        assert [site for i,site in d['final_three_plan']]==c['held_without_singleton_rows']
        assert not {str(site) for i,site in d['final_three_plan']} & {str(r['target_coordinate']) for r in b['rows']}
        assert d['target_dual_binding']==dict(base_receipt=d['base_receipt'],rank=16,size=16,
            final_rows=[dict(index=i,target_coordinate=site,evaluation_vector=table[i]) for i,site in d['final_three_plan']])
    else:
        plan=[(None,i) for i in d['singleton_site_order']] if singletons else d['metered_preflight_order']
    if a.final_three:
        pass
    elif a.singleton_site111:
        assert [i for _,i in plan]==c['remaining_singleton_sites']==list(range(111,117))
        assert c['held_without_singleton_rows']==d['held_without_singleton_rows']
        assert not any(str(i) in price['priced_sites'] for _,i in plan)
    elif physical_singleton:
        first_plan=102 if a.singleton_site102 else 96
        assert [i for _,i in plan]==c['remaining_singleton_sites']==list(range(first_plan,104))+list(range(105,117))
        assert c['held_without_singleton_rows']==d['held_without_singleton_rows']
        assert not any(str(i) in price['priced_sites'] for _,i in plan)
    elif a.singleton_resume:
        assert [i for _,i in plan]==c['remaining_singleton_sites']==list(range(91,104))+list(range(105,117))
        assert c['held_without_singleton_rows']==d['held_without_singleton_rows']
        assert not any(str(i) in price['priced_sites'] for _,i in plan)
    elif a.with_singletons:
        manifest=c['unpriced_constant_manifest']
        assert [i for _,i in plan]==[r['singleton_row_index'] for r in manifest['with_singleton_rows']]
        assert [i for _,i in plan]==list(range(82,104))+list(range(105,117))
        assert manifest['without_singleton_rows']==d['held_without_singleton_rows']
        assert not any(str(i) in price['priced_sites'] for _,i in plan)
    elif a.site79_resume:
        assert [i for _,i in plan]==[79,71,75]==c['remaining_prepriced_sites']
    elif a.site37_resume:
        assert len(plan)==10 and plan[0][1]==37 and [i for _,i in plan]==c['remaining_prepriced_sites']
    elif a.site68_resume:
        assert len(plan)==16 and plan[0][1]==68 and [i for _,i in plan]==c['remaining_prepriced_sites']
    elif a.site40_resume:
        assert len(plan)==24 and plan[0][1]==40 and [i for _,i in plan]==c['remaining_prepriced_sites']
    elif a.native_resume:
        assert len(plan)==32 and plan[0][1]==61 and [i for _,i in plan]==c['remaining_prepriced_sites']
    else:
        assert plan[:4]==[[1126,44],[1129,52],[1180,49],[1227,59]] and len(plan)==42
    assert len({i for _,i in plan})==len(plan)
    def unpack(row):
        v={tuple(k):F(x) for k,x in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    def load(meta):
        z=a.new.with_name(meta['file']).read_bytes()
        assert sha256(z).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(z))
    seed={}
    def keyed(data):
        vals={tuple(k):F(x) for k,x in data}
        assert len(vals)==len(data)
        return vals
    def summed(*parts):
        out={}
        for v in parts:
            for k,x in v.items():
                z=out.get(k,0)+x
                if z:
                    out[k]=z
                else:
                    out.pop(k,None)
        return out
    if a.singleton_site111:
        z=d['site111_archived_input']
        assert z['partial_receipt']==c['reusable_partial_work']['sha256']==d['inherited_partial_receipt']
        prior=load(c['reusable_partial_work'])
        cert=load(d['site111_native_cursor_certificate'])
        assert z['partial_receipt']==cert['archived_partial_receipt']
        assert prior['old_id']==111 and cert['target']==prior['site']==b['rows'][111]['target_coordinate']
        assert not prior['physical'] and not prior['physical_progress']
        assert 'restrictions' not in prior and 'valuation2_receipt' not in prior
        assert '111' not in c['complete_artifacts'] and '111' not in c['valuation2_artifacts']
        assert set(prior['parts'])=={'1,1'} and cert['factor']==z['stage']=='1,1'
        native,off,acc=prior['parts']['1,1']
        assert keyed(native) and len(native)==z['native_outer_terms']==131 and cert['native_order']==native
        assert off==z['cursor']==cert['zero_based_cursor']==8
        assert cert['processed_keys']==[k for k,x in native[:off]]
        assert native[off]==[cert['first_unread'],cert['first_unread_coefficient']]==[[0,21,63237],'-3/2']
        assert len(keyed(acc))==len(acc)==z['saved_accumulator_terms']==cert['partial_accumulator_nnz']==675
        assert cert['used_archived_native_order'] and cert['reconstituted_coefficient_map_equal']
        seed=dict(site111_native_outer_terms=131,site111_native_cursor=8,
                  site111_saved_partial_terms=675)
    if a.singleton_resume:
        z=d['site91_archived_inputs']
        assert z['partial_receipt']==c['reusable_partial_work']['sha256']==d['inherited_partial_receipt']
        assert z['valuation2_receipt']==c['valuation2_artifacts']['91']['sha256']
        assert c['valuation2_artifacts']['91']==d['valuation2_artifacts']['91']
        prev=load(c['reusable_partial_work'])
        assert prev['old_id']==91 and prev['site']==b['rows'][91]['target_coordinate']
        assert prev['valuation2_receipt']==z['valuation2_receipt']
        frozen={'1,1','0,0','1,-1','-1,1','0,1'}
        assert set(z['completed_factors_reused'])==frozen
        old=prev['parts']
        assert set(old)==frozen|{'1,0'}
        assert all(old[k][1]==len(old[k][0]) for k in frozen)
        high=load(c['valuation2_artifacts']['91'])
        assert high['input_valuation2']==old['1,1'][2]
        cert=load(d['site91_native_cursor_certificate'])
        native,off,part=old['1,0']
        assert cert['target']==prev['site'] and cert['archived_partial_receipt']==z['partial_receipt']
        assert cert['archived_valuation2_receipt']==z['valuation2_receipt']
        assert len(native)==115 and off==cert['zero_based_cursor']==3
        assert cert['native_order']==native and cert['processed_keys']==[k for k,x in native[:off]]
        assert native[off]==[cert['first_unread'],cert['first_unread_coefficient']]==[[1,92,64541],'-3']
        assert cert['partial_accumulator_nnz']==len(part)==333 and cert['used_archived_native_order']
        if '91' in d['complete_artifacts']:
            art=load(d['complete_artifacts']['91'])
            lo=load(d['site91_resolved_lower_factor'])
            assert lo['target']==art['target']==prev['site'] and lo['factor']=='1,0'
            assert lo['ancestor_partial']==z['partial_receipt']
            assert keyed(art['input_valuation0'])==summed(*(keyed(old[k][2]) for k in ('0,0','1,-1','-1,1')))
            assert keyed(art['input_valuation1'])==summed(keyed(old['0,1'][2]),keyed(lo['full_exact_factor']))
            assert all(art[k]==v for k,v in prev['restrictions'].items())
        seed=dict(site91_native_outer_terms=115,site91_native_cursor=3,
                  site91_saved_partial_terms=333,site91_completed_factors_verified=5)
    if a.with_singletons and 'site82_native_cursor_certificate' in d:
        meta=price['reusable_partial_stencils']
        assert meta['sha256']==d['inherited_partial_receipt']
        stored=load(meta)
        cert=load(d['site82_native_cursor_certificate'])
        v,off,z=stored['partials']['1,1']
        assert stored['old_id']==82 and stored['site']==cert['target']==b['rows'][82]['target_coordinate']
        assert cert['inherited_partial_receipt']==meta['sha256']
        assert cert['inherited_sorted_terms']==v
        assert cert['zero_based_cursor']==off==12 and cert['partial_accumulator_nnz']==len(z)==652
        native=cert['outer_native_order']
        assert len(native)==len(v)==89
        assert {tuple(k):F(x) for k,x in native}=={tuple(k):F(x) for k,x in v}
        assert native[off][0]==v[11][0]==cert['first_unread']==[1,27,61027]
        assert cert['processed_keys']==[k for k,x in native[:off]]
        assert len({tuple(k) for k in cert['processed_keys']})==off
        seed=dict(site82_native_cursor=12,site82_sorted_index_of_first_unread=11,
                  site82_outer_coefficients_checked=89,site82_inherited_partial_terms=652)
    if a.site37_resume or a.site79_resume or physical_singleton:
        if a.singleton_site102:
            num,off,size,first=102,755,3145,'6'
        elif a.singleton_site96:
            num,off,size,first=96,2403,4396,'8'
        elif a.site79_resume:
            num,off,size,first=79,3829,5397,'-8'
        else:
            num,off,size,first=37,3957,4267,'-16'
        tag=f'site{num}'
        z=d[f'{tag}_archived_inputs']
        assert z['partial_receipt']==c['reusable_partial_work']['sha256']==d['inherited_partial_receipt']
        prior=load(c['reusable_partial_work'])
        st=c['complete_artifacts'][str(num)]
        assert z['lower_receipt']==st['sha256']==d['complete_artifacts'][str(num)]['sha256']
        assert prior['old_id']==num and set(prior['physical'])=={'auxiliary_section','count5_section'}
        if physical_singleton:
            va2=c['valuation2_artifacts'][str(num)]
            assert va2==d['valuation2_artifacts'][str(num)]
            assert prior['valuation2_receipt']==va2['sha256']
        else:
            va2=price['priced_sites'][str(num)]['artifact']
        assert z['valuation2_receipt']==va2['sha256']
        low=load(st)
        assert low['valuation2_receipt']==z['valuation2_receipt']
        assert all(low[k]==v for k,v in prior['restrictions'].items())
        checkpoint=prior['physical_progress']['count7_section']
        cert=load(d[f'{tag}_physical_cursor_certificate'])
        assert cert['archived_partial_receipt']==z['partial_receipt']
        assert cert['archived_lower_receipt']==z['lower_receipt']
        assert cert['archived_valuation2_receipt']==z['valuation2_receipt']
        assert cert['source_ids']==[k for k in d['column_ids'] if k[0]==7]
        assert len(cert['source_ids'])==len(cert['seed_count7_accumulator'])==55
        assert cert['seed_count7_accumulator']==checkpoint['accumulator']
        assert checkpoint['cursor']==cert['zero_based_cursor']==off
        assert cert['processed_keys']==[k for k,x in checkpoint['entries'][:off]]
        assert [cert['first_unread_key'],cert['first_unread_coefficient']]==checkpoint['entries'][off]
        assert cert['first_unread_coefficient']==first
        if a.singleton_site96:
            assert cert['first_unread_key']==[2,29,[0,1,3,5,6,10,11,12,14]]
        if a.singleton_site102:
            assert cert['first_unread_key']==[2,36,[0,2,3,5,11,12,13,14,15]]
            assert set(prior['parts'])=={'0,0','0,1','1,-1','-1,1','1,0','1,1'}
            assert all(done==len(outer) for outer,done,_ in prior['parts'].values())
        assert cert['use_archived_native_order'] and cert['reconstituted_coefficient_map_equal']
        raw=load(va2)['d0_pullback']
        v=[((r,u,tuple(m)),F(x)) for (r,u,m),x in raw]
        n=[((r,u,tuple(m)),F(x)) for (r,u,m),x in checkpoint['entries']]
        assert cert['native_entries_matched']==len(v)==len(n)==len(dict(n))==len(dict(v))==size
        assert dict(v)==dict(n)
        assert cert['reconstituted_insertion_order_also_equal']==(v==n)
        if len(d['rows'])>prefix_size:
            t=d['rows'][prefix_size]
            assert t['linear_row_index']==num
            for k in ('auxiliary_section','count5_section'):
                assert t['component_vectors'][k]==prior['physical'][k]
            assert len(t['component_vectors']['count7_section'])==55
        seed={f'{tag}_completed_sections_verified':2,
              f'{tag}_native_physical_cursor':off,f'{tag}_native_inputs_verified':size}
    if a.site68_resume:
        z=d['site68_archived_inputs']
        assert z['partial_receipt']==c['reusable_partial_work']['sha256']==d['inherited_partial_receipt']
        prior=load(c['reusable_partial_work'])
        s68=c['complete_artifacts']['68']
        assert z['lower_receipt']==s68['sha256']==d['complete_artifacts']['68']['sha256']
        assert prior['old_id']==68 and set(prior['physical'])=={'auxiliary_section'}
        assert z['valuation2_receipt']==price['priced_sites']['68']['artifact']['sha256']
        low=load(s68)
        assert low['valuation2_receipt']==z['valuation2_receipt']
        assert all(low[k]==v for k,v in prior['restrictions'].items())
        checkpoint=prior['physical_progress']['count5_section']
        cert=load(d['site68_physical_cursor_certificate'])
        assert cert['archived_partial_receipt']==z['partial_receipt']
        assert cert['archived_lower_receipt']==z['lower_receipt']
        assert cert['source_ids']==[k for k in d['column_ids'] if k[0]==5]
        assert len(cert['source_ids'])==len(cert['seed_count5_accumulator'])==34
        assert cert['seed_count5_accumulator']==checkpoint['accumulator']
        assert checkpoint['cursor']==cert['zero_based_cursor']==74
        assert cert['processed_keys']==[k for k,x in checkpoint['entries'][:74]]
        assert [cert['first_unread_key'],cert['first_unread_coefficient']]==checkpoint['entries'][74]
        assert cert['first_unread_coefficient']=='-234'
        assert cert['use_archived_native_order'] and cert['reconstituted_coefficient_map_equal']
        from p05_full32_cartan_cumulative_85_117_site104_finish import V,accum
        h=load(price['priced_sites']['68']['artifact'])
        q1={tuple(k):F(x) for k,x in low['input_valuation1']}
        q2={tuple(k):F(x) for k,x in h['input_valuation2']}
        v=V.pre_d(q1,0)
        accum(v,1,V.pre_d(q2,1))
        assert cert['native_entries_matched']==len(v)==len(checkpoint['entries'])==6325
        native=[((r,u,tuple(m)),F(x)) for (r,u,m),x in checkpoint['entries']]
        assert len(dict(native))==len(native) and v==dict(native)
        assert cert['reconstituted_insertion_order_also_equal']==(list(v.items())==native)
        if d.get('rejected_rebuilt_order_checkpoint'):
            z0=d['rejected_rebuilt_order_checkpoint']
            buf=a.new.with_name(z0['file']).read_bytes()
            assert sha256(buf).hexdigest()==z0['sha256']
            h0=json.loads(buf)
            assert h0['rows']==c['rows'] and h0['cursor_ambiguity']['site']==68
            assert h0['metered_total']==z0['charged_work']
        if len(d['rows'])>prefix_size:
            v=d['rows'][prefix_size]
            assert v['linear_row_index']==68
            assert v['component_vectors']['auxiliary_section']==prior['physical']['auxiliary_section']
            assert len(v['component_vectors']['count5_section'])==34
        seed=dict(site68_archived_auxiliary_section_verified=True,
                  site68_native_physical_cursor=74,site68_native_inputs_verified=6325)
    if a.site40_resume:
        z=d['site40_archived_inputs']
        assert z['partial_receipt']==c['reusable_partial_work']['sha256']==d['inherited_partial_receipt']
        prior40=load(c['reusable_partial_work'])
        st40=c['complete_artifacts']['40']
        assert z['lower_receipt']==st40['sha256']==d['complete_artifacts']['40']['sha256']
        assert prior40['old_id']==40 and set(prior40['physical'])=={'auxiliary_section'}
        assert z['valuation2_receipt']==price['priced_sites']['40']['artifact']['sha256']
        assert load(st40)['valuation2_receipt']==z['valuation2_receipt']
        if len(d['rows'])>prefix_size:
            s40=d['rows'][prefix_size]
            assert s40['linear_row_index']==40
            assert s40['component_vectors']['auxiliary_section']==prior40['physical']['auxiliary_section']
            assert len(s40['component_vectors']['count5_section'])==34
        seed=dict(site40_archived_auxiliary_section_verified=True,
                  site40_archived_lower_and_valuation_two_verified=True)
    if a.native_resume and 'native_cursor_certificate' in d:
        prior=c['reusable_partial_work']
        assert prior['sha256']==d['inherited_partial_receipt']
        q=load(prior)
        v=load(d['native_cursor_certificate'])
        assert q['old_id']==61 and q['site']==v['target']
        packed,off,acc=q['parts']['0,0']
        assert v['partial_accumulator_receipt']==prior['sha256']
        assert off==v['zero_based_cursor']==37 and v['inherited_sorted_terms']==packed
        assert len(acc)==v['partial_accumulator_nnz']==659
        nv=v['outer_native_order']
        assert len(nv)==len(packed)==57
        assert {tuple(k):F(x) for k,x in nv}=={tuple(k):F(x) for k,x in packed}
        assert nv[off][0]==v['next_unread']==[1,111,60862]
        assert v['processed_keys']==[k for k,x in nv[:off]]
        assert len({tuple(k) for k in v['processed_keys']})==37
        assert packed[22][0]==v['next_unread']
        if '61' in d['complete_artifacts']:
            reloaded=load(d['complete_artifacts']['61'])
            for k,vals in q['restrictions'].items():
                assert reloaded[k]==vals
        seed=dict(native_cursor_verified=37,sorted_index_of_first_unread=22,
                  inherited_partial_terms=659,all_outer_coefficients_verified=57)
    fixed={}
    coords={}
    for k,(f,p0) in d['ordered_count9_banks'].items():
        r=int(k)
        fixed[r]=[{(rr,u,tuple(m)):F(x) for (rr,u,m),x in v} for v in load(f)['columns']]
        v=load(p0)
        assert v['fixed_bank_receipt']==f['sha256']
        if r==1:
            assert v['normalization']=='G(w)'
        assert v['column_ids']==[[9,r,j] for j in range(17)]
        coords[r]=[list(map(F,w)) for w in v['columns']]
        assert len(coords[r])==rank(coords[r])==17
    assert sorted(fixed)==[1,2]
    if singletons:
        from p05_full32_cartan_cumulative_85_117_site104_finish import V,J
        for i,meta in d['valuation2_artifacts'].items():
            q=load(meta)
            expected=[5,*b['target_evaluation_sites'][int(i)]] if a.final_three else b['rows'][int(i)]['target_coordinate']
            assert q['target']==expected
            u2={tuple(k):F(x) for k,x in q['input_valuation2']}
            assert len(u2)==len(q['input_valuation2'])
            f2={(r,u,tuple(m)):F(x) for (r,u,m),x in q['d0_pullback']}
            assert len(f2)==len(q['d0_pullback']) and f2==V.pre_d(u2,0)
            refs={}
            for (r,u,m),x in f2.items():
                if r==0:
                    k,sg=J.EV.signed_complement(sum(1<<j for j in m))
                    refs[0,u,tuple(j for j in range(16) if k>>j&1)]=x*sg*(-1)**u.bit_count()
            assert refs=={(r,u,tuple(m)):F(x) for (r,u,m),x in q['reflected_count7_pullback']}
    for key,art in d['complete_artifacts'].items():
        i=int(key)
        s=load(art)
        chk=d['valuation2_artifacts'][key] if singletons else price['priced_sites'][key]['artifact']
        q=load(chk)
        assert s['valuation2_receipt']==chk['sha256']
        expected=[5,*b['target_evaluation_sites'][i]] if a.final_three else b['rows'][i]['target_coordinate']
        assert s['target']==q['target']==expected
        for r in (1,2):
            f2={(rr,u,tuple(m)):F(x) for (rr,u,m),x in q['d0_pullback'] if rr==r}
            vals=[sum(x*col.get(k,0) for k,x in f2.items()) for col in fixed[r]]
            assert vals==list(map(F,s[f'fixed_9r{r}_read']))
            assert [dot(v,vals) for v in coords[r]]==list(map(F,s[f'ordered_9r{r}_read']))
        for j,n in ((0,5),(1,7)):
            assert all(r+16-m.bit_count()==n and F(x) for (r,u,m),x in s[f'input_valuation{j}'])
    if 'reusable_partial_work' in d:
        q=load(d['reusable_partial_work'])
        i=q['old_id']
        expected=[5,*b['target_evaluation_sites'][i]] if a.final_three else b['rows'][i]['target_coordinate']
        assert q['site']==expected
        assert q['old_id']==plan[len(d['rows'])-prefix_size][1]
        for outer,done,acc in q['parts'].values():
            assert 0<=done<=len(outer) and all(F(x) for k,x in acc)
        if (a.singleton_site102 or a.singleton_site111 or a.final_three) and str(q['old_id']) in d['complete_artifacts']:
            factors=q['parts']
            assert set(factors)=={'0,0','0,1','1,-1','-1,1','1,0','1,1'}
            assert all(done==len(outer) for outer,done,_ in factors.values())
            lo=load(d['complete_artifacts'][str(q['old_id'])])
            hi=load(d['valuation2_artifacts'][str(q['old_id'])])
            assert keyed(lo['input_valuation0'])==summed(*(keyed(factors[k][2]) for k in ('0,0','1,-1','-1,1')))
            assert keyed(lo['input_valuation1'])==summed(*(keyed(factors[k][2]) for k in ('0,1','1,0')))
            assert keyed(hi['input_valuation2'])==keyed(factors['1,1'][2])
            seed['partial_stencil_factors_checked']=len(factors)
        if singletons and q.get('restrictions'):
            meta=d['valuation2_artifacts'][str(q['old_id'])]
            assert q['valuation2_receipt']==meta['sha256']
            source=load(meta)
            for r in (1,2):
                f2={(rr,u,tuple(m)):F(x) for (rr,u,m),x in source['d0_pullback'] if rr==r}
                vals=[sum(x*col.get(k,0) for k,x in f2.items()) for col in fixed[r]]
                assert vals==list(map(F,q['restrictions'][f'fixed_9r{r}_read']))
                assert [dot(v,vals) for v in coords[r]]==list(map(F,q['restrictions'][f'ordered_9r{r}_read']))
            seed['partial_site_ordered_restrictions_checked']=q['old_id']
        if sizes:
            status=d['measured_blocker'][0][0]
            if isinstance(status,list) and status[0] in ('mixed-support inner factor','outstanding inner factor'):
                _,i,label,index,k=status
                assert i==q['old_id']
                native,cursor,_=q['parts'][label]
                assert index==cursor and native[cursor][0]==k
            if a.site40_resume or a.site68_resume or a.site37_resume or a.site79_resume or singletons:
                for kind,v in q['physical_progress'].items():
                    assert kind not in q['physical']
                    assert 0<=v['cursor']<=len(v['entries'])
                    assert len(v['accumulator'])=={3:3,5:34,7:55}[v['source_count']]
                    assert len(v['entries'])==len({(r,u,tuple(m)) for (r,u,m),x in v['entries']})
                if isinstance(status,list) and status[0] in ('full sparse section input','full sparse direct input'):
                    _,i,label,index,k=status
                    assert i==q['old_id']
                    v=q['physical_progress'][label]
                    assert v['cursor']==index and v['entries'][index][0]==k
                    if (a.singleton_site102 or a.singleton_site111) and label=='count7_section':
                        t=load(d['valuation2_artifacts'][str(i)])['d0_pullback']
                        def kv(row):
                            (r,u,m),x=row
                            return (r,u,tuple(m)),F(x)
                        assert len(t)==len(v['entries']) and dict(map(kv,t))==dict(map(kv,v['entries']))
                        seed['partial_native_terms_checked']=len(t)
                        seed['partial_first_unread_coefficient']=v['entries'][index][1]
    prefix=list(map(unpack,c['rows']))
    new=[]
    for idx,row in enumerate(d['rows'][prefix_size:]):
        i=plan[idx][1]
        if a.final_three:
            assert row['linear_row_index'] is None and row['target_chart_index']==i and row['order']==0
            assert row['target_coordinate']==[5,*b['target_evaluation_sites'][i]]
            lin=load(d['literal_linear_artifacts'][str(i)])
            assert lin['target']==row['target_coordinate'] and lin['chart_index']==i
            assert lin['literal_linear_row']==row['literal_a85']
            assert lin['independent_normal_transpose_agreement']
            assert [tuple(k) for k in lin['zero_ids_by_grade']]==[k for k in ids if k[0]==9]
            for nn,label in ((5,'covector0'),(7,'covector_minus1')):
                cov=keyed(lin[label])
                assert cov and all(r+16-m.bit_count()==nn for r,u,m in cov)
            lc={k:list(map(F,v)) for k,v in lin['components'].items()}
            if any(row['component_vectors'].get(k)!=v for k,v in lin['components'].items()):
                raise AssertionError('literal linear components differ between stored artifacts')
            lv=unpack(lin['literal_linear_row'])
            assert [lv[j] for j,k in enumerate(ids) if k[0]==5]==[
                x+y-z for x,y,z in zip(lc['linear_count5_direct'],lc['linear_count5_normal'],lc['linear_count5_section'])]
            assert [lv[j] for j,k in enumerate(ids) if k[0]==7]==lc['linear_count7_direct']
            assert not any(lv[j] for j,k in enumerate(ids) if k[0]==9)
            aux=[x+y-z for x,y,z in zip(lc['linear_aux_section0'],lc['linear_aux_section1'],lc['linear_aux_normal'])]
            assert lv[-3:]==aux[:2]+[-aux[2]]
        else:
            assert row['linear_row_index']==i and row['order']==0
            assert row['target_coordinate']==b['rows'][i]['target_coordinate']
            lv=unpack(b['rows'][i])
        art=load(d['complete_artifacts'][str(i)])
        s=unpack(row['a85_square'])
        v=unpack(row)
        assert v==[x-32*y for x,y in zip(s,lv)]
        for rr in (1,2):
            assert [s[ix[(9,rr,j)]] for j in range(17)]==list(map(F,art[f'ordered_9r{rr}_read']))
        q={k:list(map(F,v)) for k,v in row['component_vectors'].items()}
        for n,k in ((5,'count5_direct'),(7,'count7_direct_including_signed_reflection')):
            assert [s[j] for j,key in enumerate(ids) if key[0]==n]==[x-y for x,y in zip(q[k],q[f'count{n}_section'])]
        a0,h=q['auxiliary_normal'],q['auxiliary_section']
        assert s[-3:]==[h[j]-a0[j] for j in (0,1)]+[a0[2]-h[2]]
        new.append(v)
    rest='remaining_unbacked_sites' if a.final_three else ('remaining_singleton_sites' if singletons else 'remaining_prepriced_sites')
    assert d[rest]==(d['final_three_plan'][len(new):] if a.final_three else [i for _,i in plan[len(new):]])
    if a.final_three:
        seed.update(genuine_count5_r0_chart_rank=16,final_literal_A85_rows=len(new))
        if not d[rest] and not d['gate_decided']:
            assert len(d['rows'])==122 and sum(r['order']==0 for r in d['rows'])==96
            dc=[r['target_coordinate'][1:] for r in d['rows'] if r['order']==0 and r['target_coordinate'][:2]==[5,0]]
            assert len(dc)==16 and {str(k) for k in dc}=={str(k) for k in b['target_evaluation_sites']}
            seed.update(constant_layer_rows=96,negative_layer_rows=26)
            if 'positive_order_structural_price' in d:
                p0=d['positive_order_structural_price']
                assert p0['first_target']==[7,0] and p0['order']==1 and not p0['positive_physical_rows_read']
                assert p0['target_chart']['ideal']==p0['all_count7_blocks'][0]['odd_domain']==24
                seed['positive_order_preflight_only']=True
    if a.singleton_site111 and not d[rest]:
        const=[r['linear_row_index'] for r in d['rows'] if r['order']==0]
        eligible=[i for i,r in enumerate(b['rows']) if r['target_coordinate'][0]==5]
        assert len(const)==len(eligible)==len(set(const))==93 and set(const)==set(eligible)
        assert len(d['rows'])==119 and all(r['order']<=0 for r in d['rows'])
        assert len(d['held_without_singleton_rows'])==3
        assert not set(map(str,d['held_without_singleton_rows'])) & {
            str(r['target_coordinate']) for r in d['rows']}
        seed.update(singleton_backed_constant_sites=93,negative_layer_rows=26,
                    held_unbacked_constant_sites=3,singleton_backed_constant_complete=True)
    if a.site79_resume and d.get('prepriced_batch_complete'):
        assert len(d['rows'])==85 and len(new)==3 and not d['gate_decided']
        covered={r['linear_row_index'] for r in d['rows'] if r['order']==0}
        assert covered=={int(i) for i in price['priced_sites']} and len(covered)==59
        future=d['unpriced_constant_manifest']
        want=[dict(singleton_row_index=i,target_coordinate=r['target_coordinate'])
              for i,r in enumerate(b['rows']) if r['target_coordinate'][0]==5 and i not in covered]
        assert want==future['with_singleton_rows'] and len(want)==34
        missing=[[5,*s] for s in b['target_evaluation_sites'][13:]]
        assert missing==future['without_singleton_rows'] and len(missing)==3
        assert all(s not in [r['target_coordinate'] for r in b['rows']] for s in missing)
        assert future['total']==37
        seed.update(final_prepriced_constant_site_count=59,unpriced_with_singletons=34,
                    unpriced_without_singletons=3)
    M=prefix+new
    m,aug=rank([r[:-1] for r in M]),rank(M)
    comp=d['linear_comparison']
    assert (m,aug)==(comp['rank'],comp['augmented_rank'])
    def kernel(h,rows):
        ks=[]
        for q in h['homogeneous_kernel_sparse']:
            x=[F(0)]*125
            for k,v in q:
                x[ix[tuple(k)]]=F(v)
            assert not any(dot(x,r) for r in rows)
            ks.append(x)
        assert len(ks)==rank(ks)==125-h['rank']
        return ks
    old=c['linear_comparison']
    assert old['rank']==old['augmented_rank']==prefix_rank
    x=list(map(F,old['particular']))
    assert all(dot(x,r)==r[-1] for r in prefix)
    ks=kernel(old,prefix)
    assert len(ks)==125-prefix_rank
    Q=[[dot(v,r) for v in ks]+[r[-1]-dot(x,r)] for r in new]
    if a.final_three:
        assert Q==[list(map(F,v)) for v in d['inherited_affine_projection']]
    u,v=(rank([r[:-1] for r in Q]),rank(Q)) if Q else (0,0)
    assert (m,aug)==(prefix_rank+u,prefix_rank+v)
    if d['gate_decided']:
        z=list(map(F,d['separator']['coefficients']))
        assert len(z)==len(M) and aug==m+1
        assert not any(dot(z,[r[j] for r in M]) for j in range(125))
        y=dot(z,[r[-1] for r in M])
        assert y and y==F(d['separator']['target'])
    else:
        x=list(map(F,comp['particular']))
        assert len(x)==125 and all(dot(x,r)==r[-1] for r in M)
    kernel(comp,M)
    print(json.dumps(dict(schema='p05-cumulative-85-117-mixed-constant-independent-audit-v1',
        receipt=sha256(raw3).hexdigest(),preserved_rows=prefix_size,new_rows=len(new),
        carry_directions_checked=125-prefix_rank,both_ordered_restrictions_checked=len(d['complete_artifacts']),
        rank=m,augmented_rank=aug,rank_increment_on_carry=u,augmented_rank_increment_on_carry=v,
        homogeneous_directions=125-m,common_substitution=not d['gate_decided'],
        exact_separator=d['gate_decided'],no_physical_replay=True,**seed),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
