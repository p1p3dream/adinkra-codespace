#!/usr/bin/env python3
"""Audit archived Weyl reads and their lift binding without new contractions."""
from hashlib import sha256
from pathlib import Path
from tarfile import open as taropen
import json
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import DOC,INVENTORY,P,J,load


def read(x):
    return json.loads(x.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def bind(path):
    return dict(file=path.name,sha256=digest(path))


def main():
    s=DOC/'p05_full32_metric_d9_genuine_panel81_weyl_crosses-20261203'
    t=DOC/'p05_full32_metric_d9_genuine_panel83_weyl_finish-20261203'
    u=DOC/'p05_full32_metric_d9_genuine_panel81_crosses_weyl-20261203'
    stem=lambda p,s:p.with_name(p.name+s)
    fp=s.with_suffix('.json');gp=t.with_suffix('.json')
    a,b=read(fp),read(gp)
    assert b['crosses']==digest(fp)
    c=read(u.with_suffix('.json'))
    assert a['prior']==digest(u.with_suffix('.json'))
    _,_,_,W,r,_,_,G,K,_=load()
    base=8949*J.determinant(G,P)%P
    assert base==16507 and not (W@K%P).any()
    assert a['archived_82']==[z['value'] for z in c['actual_weyl_row82']]
    assert tuple(map(int,r))==(49903,53691,42927)
    hs=[]
    for z in c['tensor_columns']:
        assert z['natural']==[0,0,0]
        hs.append(z['id'])
    assert len(hs)==10
    mat=np.array([a['axes']['81']['values'],a['archived_82'],a['axes']['83']['values']],dtype=np.int64)
    assert mat.tolist()==[[15953,16605],[22165,9501],[54839,21539]]
    assert ((mat[:,1]-20143*mat[:,0])%P).tolist()==[55831,0,18101]
    assert ((r-56874*mat[:,0])%P).tolist()==[8268,0,60283]
    proofs={}
    for j,rows in (('81',[0,1]),('83',[1,2])):
        q=a['all_natural_subminors'][j]
        assert q['added_rows']==[81+i for i in rows]
        mm=mat[rows]
        det2=int((mm[0,0]*mm[1,1]-mm[0,1]*mm[1,0])%P)
        assert base*det2%P==q['unit']
        assert np.array_equal(mm@q['coefficients']%P,r[rows])
        k=3-sum(rows)
        assert q['remaining_row']==81+k
        assert q['remaining_residue']==(r[k]-mat[k]@q['coefficients'])%P
        proofs[j]=dict(q,quotient_determinant=det2)
    ell=(W[2]-np.array(b['elimination_coefficients'],dtype=np.int64)@W[:2])%P
    assert ell.tolist()==b['functional'] and not (ell@K%P).any()
    assert np.array_equal(np.array(b['elimination_coefficients'])@mat[:2]%P,mat[2])
    aug=J.determinant(np.column_stack((mat,r)),P)
    assert base*aug%P==62750*34630%P==28535
    assert b['target_residue']==34630
    i=read(INVENTORY)
    m=next(q for q in i['inventory'] if q['highest_weight']==[4,1,0,0,0])
    assert a['exact_inventory']['sha256']==digest(INVENTORY) and a['exact_inventory']['entry']==m
    charleft=DOC/'p05_full32_metric_b8_traceless_block-20261203.json'
    def descend(o,key):
        if not isinstance(o,(dict,list)):return
        if isinstance(o,dict) and o.get('output_sha256')==key:yield o
        for v in o.values() if isinstance(o,dict) else o:yield from descend(v,key)
    e,=descend(read(charleft),a['left_highest'])
    assert (e['weight_size'],e['rank'],e['minor'])==(152,151,24)
    oldarchive=stem(u,'-binding.tgz')
    with taropen(oldarchive) as tar:
        for ext,k in (('in','input_sha256'),('out','output_sha256')):
            assert sha256(tar.extractfile(f'41000/R-highest.{ext}').read()).hexdigest()==c['weyl_right_highest'][k]
    assert digest(oldarchive)==a['archived_basis']
    cu=b['cubic_trace_unit']
    assert cu['rank']==352 and cu['determinant']==33042
    newarchive=stem(t,'-binding.tgz')
    assert digest(newarchive)==b['binding_sha256']
    assert digest(stem(t,'-dots.json'))==b['axis']['literal_dot_table']
    files=[fp,gp,oldarchive,newarchive,stem(t,'-dots.json')]
    for k in ('81','83'):
        path=stem(s,f'-row{k}-dots.json')
        assert digest(path)==a['axes'][k]['literal_dot_table']
        files.append(path)
    out=dict(schema='p05-d9-weyl-natural-83-unit-v1',prime=P,evidence=[bind(p) for p in files],
        old_unit=base,retired_local_tensor_ids=hs,columns=a['ids'],reduced_matrix=mat.tolist(),target=r.tolist(),
        normalized_row_order_minor=proofs['81'],alternate_nonnatural_subset_minor=proofs['83'],
        natural_augmented_determinant=28535,remaining_row=83,remaining_target_residue=34630,
        characteristic_zero_binding=dict(left=dict(reference=bind(charleft),highest=e),
            right=dict(inventory=a['exact_inventory'],height=c['weyl_right_highest'],
                       native_norm_pivots=a['right_norms']),
            cubic_gamma_trace_minor=cu['determinant']),
        additional_direction=dict(selected=b['selected'],right_highest=b['right_highest'],
            stage=b['axis']['blocker'],charged=b['axis']['charged'],limit=b['cap'],
            durable_dot_table=b['axis']['literal_dot_table'],values_obtained=0),
        sealed_natural_rows=list(range(83)),full_literal_carry_materialized=False,
        no_natural_84_row_minor=True)
    print(json.dumps(out,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
