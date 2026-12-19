#!/usr/bin/env python3
"""Read-only audit of the three-root order-minus-one carry and its exact stencils."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_cumulative_85_117_133_negative import CUBIC,V,dot
from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args()
    raw=a.receipt.read_bytes()
    z=json.loads(raw)
    def bound(filename,key):
        b=a.receipt.with_name(filename).read_bytes()
        assert sha256(b).hexdigest()==z[key]
        return json.loads(b)
    c=bound('p05_full32_cartan_cumulative_85_117_133_leading_final-20261204.json','carry_receipt')
    ac=bound('p05_full32_cartan_cumulative_85_117_133_leading_final_audit-20261204.json','carry_audit')
    chart=bound('p05_full32_cartan_85_joint_laurent_completion-20261204.json','chart_receipt')
    pen=bound('p05_full32_cartan_cumulative_85_117_suffix-20261204.json','pair_stencil_receipt')
    banks=bound('p05_full32_cartan_cumulative_85_117_final3-20261204.json','source_order_binding')['ordered_count9_banks']
    assert len(c['rows'])==2 and z['rows'][:2]==c['rows']
    assert ac['receipt']==z['carry_receipt'] and ac['homogeneous_directions']==123
    assert z['column_ids']==c['column_ids']==chart['column_ids'] and z['no_smaller_pencil_constraints']
    ids=list(map(tuple,z['column_ids']))
    ix={k:j for j,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    assert z['order']==-1 and z['target_blocks']=={'0':[7,0],'1':[11,0],'2':[6,0],'3':[0,0]}
    assert z['genuine_target_sites']=={str(i):r['target_coordinate'] for i,r in enumerate(chart['rows'])
                                      if r['target_coordinate'][0]==3}
    sites=z['genuine_target_sites']
    assert Counter(site[1] for site in sites.values())=={0:7,1:11,2:6}
    mode_map={str(v):[list(x) for x in pairs] for v,pairs in CUBIC.items()}
    assert mode_map==z['cubic_grouped_after_pair']
    for v,p in CUBIC.items():
        words=[(a,b,c) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)
               if (a+b,c) in p]
        assert len(words)==[6,3,1][v] and all(sum(w)==v+1 for w in words)
    assert z['quadratic_pairs_by_order']=={'0':1,'1':2} and z['linear_order_zero_outer_mode']==1
    assert 0<=z['metered_total']<=15_000_000
    def load(meta):
        b=a.receipt.with_name(meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    def unpack(data):
        v={tuple(k):F(x) for k,x in data}
        assert len(v)==len(data) and all(v.values())
        return v
    def summate(*vs):
        out={}
        for v in vs:
            for k,x in v.items():
                y=out.get(k,0)+x
                if y:
                    out[k]=y
                else:
                    out.pop(k,None)
        return out
    arcs={str(pen['ordered_negative_targets'][int(i)][0]):meta for i,meta in pen['saved_stencils'].items()}
    assert len(arcs)==11 and set(z['pricing_by_site'])==set(sites)
    for i,meta in z['pricing_by_site'].items():
        assert meta['target']==sites[i] and len(meta['outer_support_minus_zero_plus'])==3
        assert meta['reusable_pair']==(i in arcs)
        if i in arcs:
            f=load(arcs[i])
            assert meta['archive']==arcs[i] and f['target']==sites[i]
            a0,b0=len(f['input_valuation0']),len(f['input_valuation1'])
            assert [a0,b0]==meta['exact_pair_prefix_nnz']
            assert sum(meta['outer_support_minus_zero_plus'])+2*a0+3*b0==meta['estimated_term_demand']
    plan=z['scheduled_archived_pair_sites']
    assert plan==sorted(map(int,arcs),key=lambda i:(z['pricing_by_site'][str(i)]['estimated_term_demand'],i))
    active_plan=plan
    local_pair_modes={0:[[-1,1],[0,0],[1,-1]],1:[[0,1],[1,0]],2:[[1,1]]}
    local_pairs={}
    unarchived='unarchived_site_selection' in z
    unarchived_resume='unarchived_native_resume' in z
    resumed_local_site=z['unarchived_native_resume']['site'] if unarchived_resume else None
    resume8=resumed_local_site==8
    resume2=resumed_local_site==2
    resume5=resumed_local_site==5
    resume9=resumed_local_site==9
    resume14=resumed_local_site==14
    resume4=resumed_local_site==4
    resume1=resumed_local_site==1
    resume13=resumed_local_site==13
    resume12=resumed_local_site==12
    resume11=resumed_local_site==11
    resume10=resumed_local_site==10
    finish10=resume10 and z['unarchived_native_resume']['cursor']==1358
    contract10=resume10 and z['unarchived_native_resume']['cursor']==2242
    finish11=resume11 and z['unarchived_native_resume']['cursor']==1485
    contract11=resume11 and z['unarchived_native_resume']['cursor']==2788
    finish12=resume12 and z['unarchived_native_resume']['cursor']==1508
    finish13=resume13 and z['unarchived_native_resume']['cursor']==1713
    finish1=resume1 and z['unarchived_native_resume']['cursor']==677
    finish4=resume4 and z['unarchived_native_resume']['cursor']==518
    finish9=resume9 and z['unarchived_native_resume']['cursor']==358
    fresh_local=z.get('unarchived_fresh',{}).get('site')
    fresh3=fresh_local==3
    local_physical=z.get('unarchived_physical_resume',{}).get('site')
    read3=local_physical==3
    read14=local_physical==14
    read1=local_physical==1
    read13=local_physical==13
    read12=local_physical==12
    noninitial_local=unarchived_resume or fresh3 or read3 or read14 or read1 or read13 or read12
    new_selection={}
    resumed={}
    row0,offset=2,0
    affine_base=c
    physical_resume=None
    resumed_physical_site=None
    if 'continuation_receipt' in z:
        site21='native_site21_resume_certificate' in z
        site20='native_site20_resume_certificate' in z
        site25='native_site25_resume_certificate' in z
        site17='native_site17_resume_certificate' in z
        site16='native_site16_resume_certificate' in z
        site18='native_site18_resume_certificate' in z
        native19='native_site19_resume_certificate' in z
        read19='physical_site19_resume_certificate' in z
        contract19=native19 and z['native_site19_resume_certificate']['cursor']==377
        finish19=native19 and z['native_site19_resume_certificate']['cursor']==1229
        read24='physical_site24_resume_certificate' in z
        native24='native_site24_resume_certificate' in z
        site24=read24 or native24
        contract24=native24 and z['native_site24_resume_certificate']['cursor']==933
        finish24=native24 and z['native_site24_resume_certificate']['cursor']==1461
        read23='physical_site23_resume_certificate' in z
        native23='native_site23_resume_certificate' in z
        site23=read23 or native23
        contract23=native23 and z['native_site23_resume_certificate']['cursor']==599
        finish23=native23 and z['native_site23_resume_certificate']['cursor']==879
        contract18=site18 and z['native_site18_resume_certificate']['cursor']==1754
        finish18=site18 and z['native_site18_resume_certificate']['cursor']==329
        contract16=site16 and z['native_site16_resume_certificate']['cursor']==1802
        finish16=site16 and z['native_site16_resume_certificate']['cursor']==357
        contract17=site17 and z['native_site17_resume_certificate']['cursor']==1944
        finish17=site17 and z['native_site17_resume_certificate']['cursor']==469
        finish25=site25 and z['native_site25_resume_certificate']['cursor']==680
        finish20=site20 and z['native_site20_resume_certificate']['cursor']==420
        finish21=site21 and z['native_site21_resume_certificate']['cursor']==2148
        prefix='p05_full32_cartan_cumulative_85_117_133_negative_'+(
            'finish10' if contract10 else 'resume10' if finish10 else 'contract11' if resume10 else 'finish11' if contract11 else 'resume11' if finish11 else 'read12' if resume11 else 'finish12' if read12 else 'resume12' if finish12 else 'read13' if resume12 else 'finish13' if read13 else 'resume13' if finish13 else 'read1' if resume13 else 'finish1' if read1 else 'resume1' if finish1 else 'finish4' if resume1 else 'resume4' if finish4 else 'read14' if resume4 else 'resume14' if read14 else 'finish9' if resume14 else 'resume9' if finish9 else 'resume5' if resume9 else 'resume2' if resume5 else 'read3' if resume2 else 'fresh3' if read3 else 'resume8' if fresh3 else 'resume0' if resume8 else 'unarchived0' if unarchived_resume else 'read19' if unarchived else 'contract19' if read19 else 'finish19' if contract19 else 'resume19' if finish19 else
            'read24' if native19 else 'contract24' if read24 else
            'finish24' if contract24 else 'resume24' if finish24 else 'read23' if site24 else
            'contract23' if read23 else 'finish23' if contract23 else 'resume23' if finish23 else
            'contract18' if site23 else 'finish18' if contract18 else 'resume18' if finish18 else
            'contract16' if site18 else 'finish16' if contract16 else
            'resume16' if finish16 else 'contract17' if site16 else
            'finish17' if contract17 else
            'resume17' if finish17 else 'finish25' if site17 else
            'resume25' if finish25 else 'finish20' if site25 else
            'resume20' if finish20 else 'finish21' if site20 else
            'resume21' if finish21 else 'resume22' if site21 else 'resume15')
        prev=bound(prefix+'-20261204.json','continuation_receipt')
        ap=bound(prefix+'_audit-20261204.json','continuation_audit')
        assert ap['receipt']==z['continuation_receipt'] and prev['rows'][:2]==c['rows']
        assert prev['carry_receipt']==z['carry_receipt'] and prev['scheduled_archived_pair_sites']==plan
        row0,offset=(25,23) if resume10 else (24,22) if resume11 else (23,21) if resume12 or read12 else (22,20) if resume13 or read13 else (21,19) if resume1 or read1 else (20,18) if resume4 else (19,17) if resume14 or read14 else (18,16) if resume9 else (17,15) if resume5 else (16,14) if resume2 else (15,13) if fresh3 or read3 else (14,12) if resume8 else (13,11) if unarchived else (12,10) if native19 or read19 else (11,9) if site24 else (10,8) if site23 else (9,7) if site18 else (8,6) if site16 else (7,5) if site17 else (6,4) if site25 else (5,3) if site20 else (4,2) if site21 else (3,1)
        assert ap['rank']==ap['augmented_rank']==row0 and ap['homogeneous_directions']==125-row0
        inherited_plan=plan+([0,8,3,2,5,9,14,4,1,13,12,11] if resume10 else [0,8,3,2,5,9,14,4,1,13,12] if resume11 else [0,8,3,2,5,9,14,4,1,13] if resume12 or read12 else [0,8,3,2,5,9,14,4,1] if resume13 or read13 else [0,8,3,2,5,9,14,4] if resume1 or read1 else [0,8,3,2,5,9,14] if resume4 else [0,8,3,2,5,9] if resume14 or read14 else [0,8,3,2,5] if resume9 else [0,8,3,2] if resume5 else [0,8,3] if resume2 else [0,8] if fresh3 or read3 else [0] if resume8 else [])
        assert len(prev['rows'])==row0 and [r['chart_row_index'] for r in prev['rows'][2:]]==inherited_plan[:offset]
        if unarchived:
            selection=z['unarchived_site_selection']
            if noninitial_local:
                assert z['prior_recovery_accounting']==prev['prior_recovery_accounting' if resume8 or fresh3 or read3 or resume2 or resume5 or resume9 or resume14 or read14 or resume4 or resume1 or read1 or resume13 or read13 or resume12 or read12 or resume11 or resume10 else 'recovery']
                assert 'failed_attempt_recovery_debit' not in z['cost_by_stage']
            else:
                recovery=z['recovery']
                failed=a.receipt.with_name(a.receipt.stem+'-failed-input.json').read_bytes()
                assert sha256(failed).hexdigest()==recovery['failed_input_receipt']
                failed_input=json.loads(failed)
                assert failed_input['rows']==prev['rows'] and failed_input['column_ids']==z['column_ids']
                assert not failed_input['new_pair_checkpoints'] and failed_input['metered_total']==0
                assert recovery['aggregate_cap']==15_000_000
            assert sum(z['cost_by_stage'].values())==z['metered_total']
            cand=selection['candidates'] if resume8 or fresh3 or read3 or resume2 or resume5 or resume9 or resume14 or read14 or resume4 or resume1 or read1 or resume13 or read13 or resume12 or read12 or resume11 or resume10 else prev['remaining_minus_one_sites']
            if resume8 or fresh3 or read3 or resume2 or resume5 or resume9 or resume14 or read14 or resume4 or resume1 or read1 or resume13 or read13 or resume12 or read12 or resume11 or resume10:
                assert selection==prev['unarchived_site_selection']
                assert sorted(set(cand)-({0,8,3,2,5,9,14,4,1,13,12,11} if resume10 else {0,8,3,2,5,9,14,4,1,13,12} if resume11 else {0,8,3,2,5,9,14,4,1,13} if resume12 or read12 else {0,8,3,2,5,9,14,4,1} if resume13 or read13 else {0,8,3,2,5,9,14,4} if resume1 or read1 else {0,8,3,2,5,9,14} if resume4 else {0,8,3,2,5,9} if resume14 or read14 else {0,8,3,2,5} if resume9 else {0,8,3,2} if resume5 else {0,8,3} if resume2 else {0,8} if fresh3 or read3 else {0}))==prev['remaining_minus_one_sites']
            def cost_key(i):
                t=prev['pricing_by_site'][str(i)]
                minus,zero,plus=t['outer_support_minus_zero_plus']
                assert not t['reusable_pair']
                return [int(minus!=0),plus,zero,t['exact_outer_work'],i]
            assert selection['candidates']==cand and selection['only_a_heuristic']
            assert selection['keys']=={str(i):cost_key(i) for i in cand}
            site=min(cand,key=cost_key)
            assert selection['selected']==site==0
            assert not prev['remaining_priced_archive_sites']
            scope=sorted(cand,key=cost_key)[:13 if resume11 or resume10 else 12 if resume12 or read12 else 11 if resume13 or read13 else 10 if resume1 or read1 else 9 if resume4 else 8 if resume14 or read14 else 7 if resume9 else 6 if resume5 else 5 if resume2 else 4 if read3 else 3 if fresh3 else 2 if unarchived_resume else 1]
            assert scope==([0,8,3,2,5,9,14,4,1,13,12,11,10] if resume11 or resume10 else [0,8,3,2,5,9,14,4,1,13,12,11] if resume12 or read12 else [0,8,3,2,5,9,14,4,1,13,12] if resume13 or read13 else [0,8,3,2,5,9,14,4,1,13] if resume1 or read1 else [0,8,3,2,5,9,14,4,1] if resume4 else [0,8,3,2,5,9,14,4] if resume14 or read14 else [0,8,3,2,5,9,14] if resume9 else [0,8,3,2,5,9] if resume5 else [0,8,3,2,5] if resume2 else [0,8,3,2] if read3 else [0,8,3] if fresh3 else [0,8] if unarchived_resume else [0])
            assert z['sequential_attempt_scope']==([10] if resume10 else [11,10] if resume11 else [12,11] if resume12 or read12 else [13,12] if resume13 or read13 else [1,13] if resume1 or read1 else [4,1] if resume4 else [14,4] if resume14 or read14 else [9,14] if resume9 else [5,9] if resume5 else [2,5] if resume2 else [3,2] if read3 else [3] if fresh3 else [8] if resume8 else scope)
            active_plan=plan+scope
            assert z['ordered_pair_modes']=={str(v):p for v,p in local_pair_modes.items()}
            assert set(z['new_pair_checkpoints'])<={str(j) for j in scope}
            new_selection=dict(selected_unarchived_site=site,no_borrowed_pair_prefix=True)
            if fresh3:
                screen=z['unarchived_fresh']
                assert screen['site']==3 and screen['requires_all_three_modes']
                assert screen['saved_screen']==prev['next_site_outer_screen']
                assert screen['saved_screen']['saved_outer_pricing']==prev['pricing_by_site']['3']
                assert screen['saved_screen']['heuristic_key']==cost_key(3)
                new_selection.update(selected_unarchived_site=3,all_three_outer_modes=True)
            if read3 or read14 or read1 or read13 or read12:
                site=local_physical
                sk=str(site)
                cert=z['unarchived_physical_resume']
                st=load(prev['row_artifacts'][sk])
                part3=load(prev['reusable_partial_work'])
                assert cert['site']==st['index']==part3['index']==site and st['site']==part3['site']==sites[sk]
                assert cert['partial_receipt']==prev['reusable_partial_work']['sha256']
                assert cert['stencil_receipt']==prev['row_artifacts'][sk]['sha256']
                assert z['row_artifacts'][sk]==prev['row_artifacts'][sk]
                assert cert['local_pair_receipt']==prev['new_pair_checkpoints'][sk]['sha256']
                assert z['new_pair_checkpoints'][sk]==prev['new_pair_checkpoints'][sk]==part3['local_pair_prefix_receipt']
                assert cert['completed_pair_terms']==cert['completed_cubic_factors']==6
                assert len(part3['stencil_parts'])==12
                for k,v in part3['stencil_parts'].items():
                    g,i=k.split(':')
                    assert v['cursor']==len(v['entries']) and v['accumulator']==st[f'{g}_terms'][i]
                physical_resume=part3['physical']
                resumed_physical_site=site
                completed={'combined:3:direct','combined:3:section','combined:5:direct','combined:5:section'}
                if read1 or read14 or read13 or read12:
                    completed.add('combined:7:direct')
                    tag,pos,length,key,co={
                        1:('combined:7:section',2547,6432,[1,158,[1,2,3,4,5,6,7,10,11,13]],'-432'),
                        14:('combined:7:section',5959,7035,[0,15,[0,1,2,5,6,9,10,11,15]],'162'),
                        13:('combined:7:section',6937,10130,[0,27,[0,1,2,5,6,8,9,11,12]],'164'),
                        12:('combined:7:section',5527,10067,[0,156,[0,2,3,6,7,8,11,12,13]],'114'),
                    }[site]
                else:
                    tag,pos,length,key,co=('combined:7:direct',437,12037,[1,158,[1,2,3,4,5,10,11,13,14,15]],'-7551/2')
                assert set(physical_resume)==set(cert['completed_reads'])==completed
                assert set(part3['physical_progress'])=={cert['label']}=={tag}
                t=part3['physical_progress'][tag]
                assert cert['cursor']==t['cursor']==pos and cert['native_len']==len(t['entries'])==length
                assert cert['accumulator_width']==len(t['partial'])==55
                assert t['entries'][pos]==[cert['first_unread'],cert['first_unread_coefficient']]==[key,co]
                assert cert['literal_input_map_equal']
                new_selection.update(selected_unarchived_site=site)
                new_selection.update({f'site{site}_physical_resume_cursor':pos,
                                      f'site{site}_completed_reads_reused':len(completed)})
            if unarchived_resume:
                part0=load(prev['reusable_partial_work'])
                cert=z['unarchived_native_resume']
                ik=resumed_local_site
                sk0=str(ik)
                assert cert['site']==part0['index']==ik and part0['site']==sites[sk0]
                assert cert['partial_receipt']==prev['reusable_partial_work']['sha256']
                assert z['new_pair_checkpoints'][sk0]==prev['new_pair_checkpoints'][sk0]==part0['local_pair_prefix_receipt']
                assert cert['local_pair_receipt']==prev['new_pair_checkpoints'][sk0]['sha256']
                assert not part0['physical'] and not part0['physical_progress']
                pieces=part0['stencil_parts']
                tag,pos,length,support,key,coef,factors={
                    0:('triple:2;1',897,1362,6008,[2,37,64679],'-14',5),
                    8:('triple:2;0',781,1748,5579,[1,123,59107],'16',4),
                    2:('triple:2;0',1316,1543,5327,[3,9,61054],'8',4),
                    5:('triple:1;1',635,905,5689,[1,221,64734],'40',3),
                    9:(('triple:2;1',358,1679,4608,[1,147,63082],'3',5) if finish9 else
                       ('triple:0;1',100,107,1660,[0,151,65468],'16',0)),
                    14:('triple:1;1',897,1026,6746,[0,127,60857],'16',3),
                    4:(('triple:2;1',518,1929,6716,[3,129,32475],'5',5) if finish4 else
                       ('triple:1;1',505,1905,7149,[1,43,49003],'6',3)),
                    1:(('triple:2;0',677,2334,7844,[2,31,20347],'-14',4) if finish1 else
                       ('triple:1;0',458,1467,3832,[2,13,61279],'-112',1)),
                    13:(('triple:2;0',1713,2186,15035,[1,154,31660],'-16',4) if finish13 else
                        ('triple:1;1',159,2077,4457,[1,63,16254],'22',3)),
                    12:(('triple:2;0',1508,2186,14684,[2,47,12251],'4',4) if finish12 else
                        ('triple:2;-1',1866,2186,4555,[3,58,46063],'-24',2)),
                    11:(('triple:2;1',2788,2971,16160,[1,150,63789],'-10',5) if contract11 else
                        ('triple:2;0',1485,2971,12807,[2,152,60284],'-8',4) if finish11 else
                        ('triple:2;-1',1953,2971,4094,[3,9,48495],'-52',2)),
                    10:(('triple:2;1',2242,3149,17627,[3,24,31710],'-2',5) if contract10 else
                        ('triple:2;0',1358,3149,12567,[2,199,31903],'20',4) if finish10 else
                        ('triple:2;-1',1774,3149,4201,[3,150,54975],'-32',2)),
                }[ik]
                assert sum(k.startswith('pair:') and v['cursor']==len(v['entries']) for k,v in pieces.items())==cert['completed_pair_terms']==6
                assert sum(k.startswith('triple:') and v['cursor']==len(v['entries']) for k,v in pieces.items())==cert['completed_cubic_factors']==factors
                assert cert['label']==tag
                t=pieces[tag]
                assert t['cursor']==cert['cursor']==pos and len(t['entries'])==cert['native_len']==length
                assert len(unpack(t['accumulator']))==cert['accumulator_nnz']==support
                assert t['entries'][pos]==[cert['first_unread'],cert['first_unread_coefficient']]==[key,coef]
                new_selection.update({f'site{ik}_resume_cursor':pos,f'site{ik}_reused_pair_terms':6,
                                      f'site{ik}_reused_cubic_factors':factors},
                                     prior_recovery_debit_carried=z['prior_recovery_accounting']['debited_prior_work'])
            for sk,meta in z['new_pair_checkpoints'].items():
                pp=load(meta)
                assert pp['site']==sites[sk] and str(pp['index'])==sk and pp['inherited_pair'] is None
                assert pp['ordered_modes']==z['ordered_pair_modes']
                assert [len(unpack(pp['outer'][str(j)])) for j in (-1,0,1)]=={
                    '0':[0,24,83],'8':[0,25,94],'3':[1,31,75],'2':[1,31,84],'5':[1,29,85],'9':[1,31,87],'14':[1,32,96],'4':[4,51,97],'1':[2,46,106],'13':[4,54,107],'12':[4,54,107],'11':[2,48,121],'10':[3,49,121]}[sk]==prev['pricing_by_site'][sk]['outer_support_minus_zero_plus']
                terms={j:unpack(v) for j,v in pp['pair_terms'].items()}
                assert set(terms)=={f'{a},{b}' for words in local_pair_modes.values() for a,b in words}
                if sk in {'0','8'}:
                    assert not terms['-1,1']
                else:
                    new_selection[f'site{sk}_minus_plus_pair_support']=len(terms['-1,1'])
                for k,words in local_pair_modes.items():
                    v=unpack(pp['pair'][str(k)])
                    assert v==unpack(pp['native_pair_entries'][str(k)])
                    assert v==summate(*(terms[f'{a},{b}'] for a,b in words))
                    assert all(r+16-m.bit_count()==3+2*k for r,u,m in v)
                local_pairs[sk]=pp
                if noninitial_local:
                    if (resume8 and sk=='0') or ((fresh3 or read3) and sk in {'0','8'}) or (resume2 and sk in {'0','8','3'}) or (resume5 and sk in {'0','8','3','2'}) or (resume9 and sk in {'0','8','3','2','5'}) or ((resume14 or read14) and sk in {'0','8','3','2','5','9'}) or (resume4 and sk in {'0','8','3','2','5','9','14'}) or ((resume1 or read1) and sk in {'0','8','3','2','5','9','14','4'}) or ((resume13 or read13) and sk in {'0','8','3','2','5','9','14','4','1'}) or ((resume12 or read12) and sk in {'0','8','3','2','5','9','14','4','1','13'}) or (resume11 and sk in {'0','8','3','2','5','9','14','4','1','13','12'}) or (resume10 and sk in {'0','8','3','2','5','9','14','4','1','13','12','11'}):
                        assert z['new_pair_checkpoints'][sk]==prev['new_pair_checkpoints'][sk]
                        continue
                    actual=z['current_site_work'][sk]
                    if (read3 or read14 or read1 or read13 or read12) and sk==str(local_physical):
                        assert actual['selected_outer_work']==actual['literal_pair_work']==actual['literal_cubic_work']==0
                    elif sk==str(resumed_local_site):
                        assert actual['selected_outer_work']==actual['literal_pair_work']==0
                        tag=z['unarchived_native_resume']['label']
                        assert pp['native_pair_entries'][tag[7:].split(';')[0]]==part0['stencil_parts'][tag]['entries']
                    else:
                        assert actual['selected_outer_work']==z['cost_by_stage']['selected_outer_materialization']
                        assert actual['literal_pair_work']==z['cost_by_stage']['literal_missing_pair_prefixes']
                    new_selection[f'site{sk}_local_pair_support']=actual['pair_support']
                    new_selection[f'site{sk}_local_pair_work']=actual['literal_pair_work']
                else:
                    actual=z['selected_site_actual_work']
                    assert actual['selected_outer_work']==z['cost_by_stage']['selected_outer_materialization']
                    assert actual['literal_pair_work']==z['cost_by_stage']['literal_missing_pair_prefixes']
                    debit=z['cost_by_stage'][recovery['replay_debit_stage']]
                    assert debit==recovery['debited_prior_work']==sum(z['cost_by_stage'][k] for k in (
                        'load_exact_archived_heads_no_rebuild','selected_outer_materialization','literal_missing_pair_prefixes'))
                    new_selection.update(local_pair_support=actual['pair_support'],
                                         local_pair_work=actual['literal_pair_work'],
                                         selected_outer_work=actual['selected_outer_work'],
                                         failed_attempt_work_debited=debit)
                assert actual['zero_outer_modes']==([] if sk not in {'0','8'} else [-1])
                assert actual['pair_support']==[len(pp['pair'][str(j)]) for j in range(3)]
        assert z['rows'][:row0]==prev['rows'] and z['sequential_attempt_scope']==active_plan[offset:offset+2]
        assert all(prev['row_artifacts'][str(i)]==z['row_artifacts'][str(i)] for i in inherited_plan[:offset])
        assert set(z['row_artifacts'])<={str(i) for i in active_plan[:offset+2]} and len(z['rows'])<=row0+2
        assert 'genuine_count_three_outer_preflight' not in z['cost_by_stage']
        for i,meta in prev['pricing_by_site'].items():
            assert all(z['pricing_by_site'][i][k]==v for k,v in meta.items())
        affine_base=prev
        resumed.update(preserved_site_15=True,no_pricing_replay=True)
        if read23 or read24 or read19:
            site=19 if read19 else 24 if read24 else 23
            sk=str(site)
            resumed_physical_site=site
            cursor,size,key,coef={
                19:(5018,16690,[0,111,[0,2,3,4,6,7,9,11,13]],'-624'),
                24:(12267,16683,[0,163,[1,3,5,6,7,8,9,13,14]],'-912'),
                23:(10065,13756,[0,160,[1,2,5,6,8,11,12,13,15]],'-48'),
            }[site]
            cert=z[f'physical_site{site}_resume_certificate']
            native=load(prev['reusable_partial_work'])
            assert cert['index']==native['index']==site and cert['site']==native['site']==sites[sk]
            assert cert['ancestor']==z['partial_ancestor']==prev['reusable_partial_work']['sha256']
            assert z['row_artifacts'][sk]==prev['row_artifacts'][sk]
            assert cert['stencil_receipt']==prev['row_artifacts'][sk]['sha256']
            st=load(prev['row_artifacts'][sk])
            assert st['reused_pair_prefix_receipt']==native['reused_pair_prefix_receipt']==arcs[sk]
            assert len(cert['completed_factors_reused'])==9
            assert set(cert['completed_factors_reused'])==set(native['stencil_parts'])
            for k,v in native['stencil_parts'].items():
                g,idx=k.split(':')
                assert v['cursor']==len(v['entries']) and v['accumulator']==st[f'{g}_terms'][idx]
            tag='combined:7:section'
            assert cert['label']==tag and set(native['physical_progress'])=={tag}
            t=native['physical_progress'][tag]
            assert cert['cursor']==t['cursor']==cursor
            assert cert['native_len']==len(t['entries'])==size
            assert cert['accumulator_width']==len(t['partial'])==55
            assert t['entries'][cursor]==[cert['first_unread'],cert['first_unread_coefficient']]==[key,coef]
            physical_resume=native['physical']
            assert set(physical_resume)==set(cert['completed_reads_reused'])=={
                'combined:3:direct','combined:3:section','combined:5:direct','combined:5:section','combined:7:direct'}
            assert cert['no_factor_replay'] and cert['literal_section_input_map_equal']
            resumed.update({f'site{site}_physical_resume_cursor':cursor,f'site{site}_reused_factors':9,
                            'completed_physical_components_reused':5})
        if site21 or site20 or site25 or site17 or site16 or site18 or native23 or native24 or native19:
            site=19 if native19 else 24 if native24 else 23 if native23 else 18 if site18 else 16 if site16 else 17 if site17 else 25 if site25 else 20 if site20 else 21
            sk=str(site)
            cert=z[f'native_site{site}_resume_certificate']
            assert cert['index']==site and cert['site']==sites[sk]
            assert cert['ancestor']==z['partial_ancestor']==prev['reusable_partial_work']['sha256']
            native=load(prev['reusable_partial_work'])
            assert native['site']==sites[sk] and native['index']==site
            assert not native['physical'] and not native['physical_progress']
            pp=native['stencil_parts']
            if contract19:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',3915,377,11990,[0,148,65044],'-13',1,8
            elif finish19:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',3915,1229,13084,[1,75,40854],'-8',1,7
            elif native19:
                label,size,off,terms,key,coef,npair,nf='triple:2;-1',3915,2674,4411,[2,31,40255],'-6',1,5
            elif contract24:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',3751,933,17296,[1,53,56147],'2',1,8
            elif finish24:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',3751,1461,13160,[1,123,48183],'-8',1,7
            elif site24:
                label,size,off,terms,key,coef,npair,nf='triple:2;-1',3751,3099,4285,[2,157,52183],'-8',1,5
            elif contract23:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',3424,599,14124,[1,15,40839],'-2',1,8
            elif finish23:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',3424,879,11116,[1,53,63767],'-28',1,7
            elif site23:
                label,size,off,terms,key,coef,npair,nf='triple:1;0',1834,1615,4750,[2,118,62431],'24',0,4
            elif contract18:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',2322,1754,11918,[2,229,28405],'-22',1,8
            elif finish18:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',2322,329,8485,[1,105,32169],'-11/2',1,7
            elif site18:
                label,size,off,terms,key,coef,npair,nf='triple:1;0',2214,1534,4964,[2,22,63343],'6',0,4
            elif contract16:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',2322,1802,11923,[2,247,27127],'-16',1,8
            elif finish16:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',2322,357,8754,[1,113,59249],'9',1,7
            elif site16:
                label,size,off,terms,key,coef,npair,nf='triple:1;0',2214,1549,5000,[2,31,24511],'-12',0,4
            elif contract17:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',2368,1944,11967,[3,29,23519],'32',1,8
            elif finish17:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',2368,469,10066,[1,159,36789],'8',1,7
            elif site17:
                label,size,off,terms,key,coef,npair,nf='triple:1;0',2027,1395,4907,[2,8,65453],'-9',0,4
            elif finish25:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',2365,680,9386,[1,53,48609],'-1',1,8
            elif site25:
                label,size,off,terms,key,coef,npair,nf='triple:1;1',1020,188,5379,[0,127,55274],'-16',0,6
            elif finish20:
                label,size,off,terms,key,coef,npair,nf='triple:2;1',2267,420,8157,[1,23,31686],'-11',1,8
            elif site20:
                label,size,off,terms,key,coef,npair,nf='triple:2;-1',2267,1765,1630,[2,82,64217],'-8',1,5
            elif finish21:
                label,size,off,terms,key,coef,npair,nf='triple:2;0',2250,2148,6913,[3,30,52987],'-8',1,7
            else:
                label,size,off,terms,key,coef,npair,nf='triple:1;0',945,695,1711,[1,215,56316],'8',0,4
            assert len(cert['completed_factors_reused'])==nf
            assert set(cert['completed_factors_reused'])=={k for k,v in pp.items() if v['cursor']==len(v['entries'])}
            assert set(pp)==set(cert['completed_factors_reused'])|{label}
            t=pp[label]
            assert cert['label']==label and cert['native_len']==len(t['entries'])==size
            assert cert['cursor']==t['cursor']==off and cert['accumulator_nnz']==len(unpack(t['accumulator']))==terms
            assert t['entries'][off]==[cert['first_unread'],cert['first_unread_coefficient']]==[key,coef]
            assert native['reused_pair_prefix_receipt']==arcs[sk]
            assert unpack(t['entries'])==unpack(load(arcs[sk])[f'input_valuation{npair}'])
            if sk in z['row_artifacts']:
                st=load(z['row_artifacts'][sk])
                for k in cert['completed_factors_reused']:
                    g,idx=k.split(':')
                    assert pp[k]['accumulator']==st['pair_terms' if g=='pair' else 'triple_terms'][idx]
                assert all(unpack(st['outer'][str(j)])==unpack(pp[f'pair:{j},{-j}']['entries']) for j in (-1,0,1))
            resumed.update({f'site{site}_resume_cursor':off,f'site{site}_reused_factors':nf,
                            'preserved_site_22':True})
    if 'native_resume_certificate' in z:
        prev=bound('p05_full32_cartan_cumulative_85_117_133_negative-20261204.json','prior_receipt')
        ap=bound('p05_full32_cartan_cumulative_85_117_133_negative_audit-20261204.json','prior_audit')
        assert ap['receipt']==z['prior_receipt'] and prev['rows']==c['rows'] and not prev['row_artifacts']
        assert prev['carry_receipt']==z['carry_receipt'] and prev['scheduled_archived_pair_sites']==plan
        assert ap['new_rows']==0 and ap['homogeneous_directions']==123
        assert 'genuine_count_three_outer_preflight' not in z['cost_by_stage']
        for i,meta in prev['pricing_by_site'].items():
            assert all(z['pricing_by_site'][i][k]==v for k,v in meta.items())
        cert=z['native_resume_certificate']
        assert plan[0]==cert['index']==z['start_site']==15
        assert cert['ancestor']==z['partial_ancestor']==prev['reusable_partial_work']['sha256']
        prior=load(prev['reusable_partial_work'])
        assert cert['site']==prior['site']==sites['15'] and prior['index']==15
        assert not prior['physical'] and not prior['physical_progress']
        pp=prior['stencil_parts']
        assert len(cert['completed_factors_reused'])==7
        assert set(cert['completed_factors_reused'])=={k for k,v in pp.items() if v['cursor']==len(v['entries'])}
        assert set(pp)==set(cert['completed_factors_reused'])|{'triple:2;0'}
        t=pp['triple:2;0']
        assert cert['label']=='triple:2;0' and cert['native_len']==len(t['entries'])==1504
        assert cert['cursor']==t['cursor']==1370 and cert['accumulator_nnz']==len(unpack(t['accumulator']))==6988
        assert t['entries'][1370]==[cert['first_unread'],cert['first_unread_coefficient']]==[[3,71,55791],'4']
        assert prior['reused_pair_prefix_receipt']==arcs['15']
        assert unpack(t['entries'])==unpack(load(arcs['15'])['input_valuation1'])
        assert len(z['rows'])<=3 and set(z['row_artifacts'])<={'15'}
        if '15' in z['row_artifacts']:
            s=load(z['row_artifacts']['15'])
            for k in cert['completed_factors_reused']:
                g,idx=k.split(':')
                assert pp[k]['accumulator']==s['pair_terms' if g=='pair' else 'triple_terms'][idx]
            assert all(unpack(s['outer'][str(j)])==unpack(pp[f'pair:{j},{-j}']['entries']) for j in (-1,0,1))
        resumed=dict(resume_cursor=1370,reused_factors=7,first_site_only=True,no_pricing_replay=True)
    if 'native_site22_resume_certificate' in z:
        prev=bound('p05_full32_cartan_cumulative_85_117_133_negative_site22-20261204.json','native_stop_receipt')
        ap=bound('p05_full32_cartan_cumulative_85_117_133_negative_site22_audit-20261204.json','native_stop_audit')
        assert ap['receipt']==z['native_stop_receipt'] and prev['rows']==affine_base['rows']
        assert prev['continuation_receipt']==z['continuation_receipt'] and prev['scheduled_archived_pair_sites']==plan
        assert ap['new_rows']==0 and ap['homogeneous_directions']==122
        cert=z['native_site22_resume_certificate']
        assert cert['index']==22 and cert['site']==sites['22']
        assert cert['ancestor']==z['partial_ancestor']==prev['reusable_partial_work']['sha256']
        prior=load(prev['reusable_partial_work'])
        assert cert['site']==prior['site'] and prior['index']==22
        assert not prior['physical'] and not prior['physical_progress']
        pp=prior['stencil_parts']
        assert len(cert['completed_factors_reused'])==7
        assert set(cert['completed_factors_reused'])=={k for k,v in pp.items() if v['cursor']==len(v['entries'])}
        assert set(pp)==set(cert['completed_factors_reused'])|{'triple:2;0'}
        t=pp['triple:2;0']
        assert cert['label']=='triple:2;0' and cert['native_len']==len(t['entries'])==2166
        assert cert['cursor']==t['cursor']==1497 and cert['accumulator_nnz']==len(unpack(t['accumulator']))==6860
        assert t['entries'][1497]==[cert['first_unread'],cert['first_unread_coefficient']]==[[2,41,59370],'-8']
        assert prior['reused_pair_prefix_receipt']==arcs['22']
        assert unpack(t['entries'])==unpack(load(arcs['22'])['input_valuation1'])
        if '22' in z['row_artifacts']:
            s=load(z['row_artifacts']['22'])
            for k in cert['completed_factors_reused']:
                g,idx=k.split(':')
                assert pp[k]['accumulator']==s['pair_terms' if g=='pair' else 'triple_terms'][idx]
            assert all(unpack(s['outer'][str(j)])==unpack(pp[f'pair:{j},{-j}']['entries']) for j in (-1,0,1))
        resumed.update(site22_resume_cursor=1497,site22_reused_factors=7)
    archived={}
    for i,meta in z['row_artifacts'].items():
        if i in {str(j) for j in plan[:offset]}:
            continue
        f=load(meta)
        assert f['index']==int(i) and f['site']==sites[i]
        if physical_resume is not None and i==str(resumed_physical_site):
            archived[i]=unpack(f['combined_by_input_order']['2'])
            continue
        pairs={int(k):unpack(v) for k,v in f['pair'].items()}
        if i in local_pairs:
            assert f['local_pair_prefix_receipt']==z['new_pair_checkpoints'][i]
            assert all(f[k]==local_pairs[i][k] for k in ('outer','pair_terms','pair'))
            assert 'reused_pair_prefix_receipt' not in f
            if unarchived_resume and i==str(resumed_local_site):
                for k,v in part0['stencil_parts'].items():
                    if k.startswith('triple:') and v['cursor']==len(v['entries']):
                        assert v['accumulator']==f['triple_terms'][k.split(':')[1]]
        else:
            assert f['reused_pair_prefix_receipt']==arcs[i]
            base=load(arcs[i])
            assert pairs[1]==unpack(base['input_valuation0']) and pairs[2]==unpack(base['input_valuation1'])
            assert set(f['pair_terms'])=={'-1,1','0,0','1,-1'}
            assert pairs[0]==summate(*(unpack(v) for v in f['pair_terms'].values()))
        for s,v in pairs.items():
            assert all(r+16-m.bit_count()==3+2*s for r,u,m in v)
        terms={k:unpack(v) for k,v in f['triple_terms'].items()}
        us={int(k):unpack(v) for k,v in f['combined_by_input_order'].items()}
        lin=unpack(f['linear_input_order_zero'])
        assert lin==unpack(f['outer']['1'])
        for v,p in CUBIC.items():
            P=summate(*(terms[f'{a};{b}'] for a,b in p))
            assert P==unpack(f['cubic_by_input_order'][str(v)])
            assert us[v]==summate(P,{k:-80*x for k,x in pairs[v+1].items()} if v<2 else {},
                                  {k:1536*x for k,x in lin.items()} if v==0 else {})
            assert all(r+16-m.bit_count()==5+2*v for r,u,m in us[v])
        archived[i]=us[2]
    def dense(row):
        d=unpack(row['nonzero_left'])
        assert set(d)<=set(ids)
        return [d.get(k,F(0)) for k in ids]+[F(row['target'])]
    def kernel(comp,matrix):
        k=[]
        for sparse in comp['homogeneous_kernel_sparse']:
            x=[F(0)]*125
            for j,v in sparse:
                x[ix[tuple(j)]]=F(v)
            assert not any(dot(x,r[:-1]) for r in matrix)
            k.append(x)
        assert len(k)==rank(k)==125-comp['rank']
        return k
    orig=[dense(r) for r in affine_base['rows']]
    fit=affine_base['linear_comparison']
    original=list(map(F,fit['particular']))
    assert all(dot(original,r[:-1])==r[-1] for r in orig)
    basis=kernel(fit,orig)
    assert len(basis)==125-fit['rank']
    comps=[]
    fixed={}
    for i,r in enumerate(z['rows'][row0:],offset):
        site=r['chart_row_index']
        s=str(site)
        assert site==active_plan[i] and r['target_coordinate']==sites[s] and r['order']==-1
        v=dense(r)
        p=r['component_vectors']
        if site==resumed_physical_site and physical_resume is not None:
            assert all(p[k]==v for k,v in physical_resume.items())
        val={}
        for n in (3,5,7):
            d,h=[list(map(F,p[f'combined:{n}:{k}'])) for k in ('direct','section')]
            assert len(d)==len(h)=={3:3,5:34,7:55}[n]
            val[n]=[x-y for x,y in zip(d,h)]
        assert v[-3:]==[-val[3][0],-val[3][1],val[3][2]]
        for n in (5,7):
            assert val[n]==[x for x,k in zip(v,ids) if k[0]==n]
        f=V.pre_d(archived[s],0)
        for r0,(fm,om) in banks.items():
            r0=int(r0)
            if r0 not in fixed:
                fixed[r0]=load(fm)['columns'],load(om)
            cols,ordered=fixed[r0]
            vals=[sum(F(x)*f.get((r,u,tuple(m)),0) for (r,u,m),x in col) for col in cols]
            assert vals==list(map(F,p[f'combined:fixed9r{r0}']))
            assert [dot(map(F,v),vals) for v in ordered['columns']]==[v[ix[(9,r0,j)]] for j in range(17)]
        comps.append(v)
    X=orig+comps
    m,n=rank([r[:-1] for r in X]),rank(X)
    P=[[dot(v,r[:-1]) for v in basis]+[r[-1]-dot(original,r[:-1])] for r in comps]
    m0,n0=(rank([r[:-1] for r in P]),rank(P)) if P else (0,0)
    assert (m,n)==(fit['rank']+m0,fit['augmented_rank']+n0)
    k=z['linear_comparison']
    assert (m,n)==(k['rank'],k['augmented_rank'])
    kernel(k,X)
    if z['gate_decided']:
        t=list(map(F,z['separator']['weights']))
        assert not any(dot(t,[r[j] for r in X]) for j in range(125))
        assert dot(t,[r[-1] for r in X])==F(z['separator']['target'])!=0
    else:
        w=list(map(F,k['particular']))
        assert len(w)==125 and all(dot(w,r[:-1])==r[-1] for r in X)
    projected={}
    if (physical_resume is not None or noninitial_local) and P:
        j=next((i for i,c in enumerate(P[0][:-1]) if c),None)
        prefix=f'site{fresh_local if fresh3 else resumed_local_site if unarchived_resume else resumed_physical_site}_'
        projected={prefix+k:v for k,v in dict(exact_target=str(comps[0][-1]),
                       residual_on_inherited_particular=str(P[0][-1]),
                       nonzero_inherited_projections=sum(bool(c) for c in P[0][:-1]),
                       first_projected_index=j,
                       first_projected_coefficient=str(P[0][j]) if j is not None else None).items()}
    coverage={}
    if resumed_physical_site==19 or noninitial_local:
        covered={r['chart_row_index'] for r in z['rows'][2:]}
        remaining=sorted(int(i) for i in sites if int(i) not in covered)
        by_degree={str(r):[i for i in remaining if sites[str(i)][1]==r] for r in range(3)}
        assert remaining==z['remaining_minus_one_sites']
        assert z['remaining_priced_archive_sites']==[i for i in plan if i not in covered]
        assert by_degree==z['remaining_minus_one_by_radical_degree']
        coverage=dict(prepriced_block_complete=set(plan)<=covered,remaining_minus_one_by_radical_degree=by_degree)
        if resume10:
            assert z['all_negative_rows_complete']==(not remaining)
            coverage['all_negative_rows_complete']=not remaining
        if ((resume8 and 8 in covered) or ((fresh3 or read3) and 3 in covered) or (resume2 and 2 in covered) or (resume5 and 5 in covered) or (resume9 and 9 in covered) or ((resume14 or read14) and 14 in covered) or (resume4 and 4 in covered) or ((resume1 or read1) and 1 in covered) or ((resume13 or read13) and 13 in covered) or ((resume12 or read12) and 12 in covered) or (resume11 and 11 in covered)) and remaining and not z['gate_decided']:
            next_site=min(remaining,key=cost_key)
            assert z['next_site_outer_screen']==dict(site=next_site,heuristic_key=cost_key(next_site),
                saved_outer_pricing=prev['pricing_by_site'][str(next_site)],
                not_materialized=str(next_site) not in z['current_site_work'])
            coverage['next_unread_outer_screen_site']=next_site
    partial={}
    if z.get('reusable_partial_work'):
        part=load(z['reusable_partial_work'])
        i=active_plan[offset+len(comps)]
        assert part['site']==sites[str(i)] and part['index']==i
        if unarchived:
            if str(i) in local_pairs:
                assert part['local_pair_prefix_receipt']==z['new_pair_checkpoints'][str(i)]
                pp=local_pairs[str(i)]
                for k,v in pp['pair_terms'].items():
                    p0=part['stencil_parts'][f'pair:{k}']
                    assert p0['cursor']==len(p0['entries']) and p0['accumulator']==v
        else:
            assert part['reused_pair_prefix_receipt']==arcs[str(i)]
        stage=z['measured_blocker'][0][0]
        if isinstance(stage,list) and stage[0]=='literal ordered inner term':
            _,k,tag,pos,key=stage
            t=part['stencil_parts'][tag]
            assert k==i and t['cursor']==pos and t['entries'][pos][0]==key
            if unarchived and tag.startswith('triple:'):
                native_order=local_pairs[str(i)]['native_pair_entries'][tag[7:].split(';')[0]]
                assert t['entries']==native_order
            partial=dict(partial_site=i,partial_factor=tag,cursor=pos,native_terms=len(t['entries']),
                         next_key=key,next_coefficient=t['entries'][pos][1],
                         partial_terms=len(unpack(t['accumulator'])),
                         completed_factors=[k for k,v in part['stencil_parts'].items() if v['cursor']==len(v['entries'])])
        elif isinstance(stage,list) and stage[0] in ('literal full-field leading read','literal full-field fixed count9 read'):
            _,k,tag,pos,key=stage
            t=part['physical_progress'][tag]
            assert k==i and t['cursor']==pos and t['entries'][pos][0]==key
            accum=list(map(F,t['partial']))
            partial=dict(partial_site=i,partial_physical_component=tag,cursor=pos,native_terms=len(t['entries']),
                         next_key=key,next_coefficient=t['entries'][pos][1],
                         accumulator_width=len(accum),completed_physical_components=sorted(part['physical']))
    print(json.dumps(dict(schema='p05-85-117-133-minus-one-independent-audit-v1',
        receipt=sha256(raw).hexdigest(),preserved_rows=row0,genuine_minus_one_coordinates=24,
        archived_pair_candidates=11,first_priced_site=active_plan[offset] if not unarchived else None,new_rows=len(comps),rank=m,augmented_rank=n,
        inherited_directions_checked=len(basis),homogeneous_directions=125-m,rank_increment=[m0,n0],
        separator=z['gate_decided'],literal_ordered_count9_reads_checked=len(comps),
        no_inherited_physical_replay=True,**resumed,**projected,**coverage,**partial,**new_selection),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
