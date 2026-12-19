#!/usr/bin/env python3
"""Append the two remaining Laurent blocks with the three sealed input banks."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_low_augmentation as K
import p05_full32_cartan_85_joint_disjoint_constant as V

P,E,S,C,J,cl,B,M,W,L=K.P,K.E,K.S,K.C,K.J,K.cl,K.B,K.M,K.W,K.L
BASE='47284310a4a6d8b8c339f4bcb7089dc1d9a669bc3d4d55bfc6769264fc2c3066'
R0='815a398ad450a4f41528e82c6aae7796104ced10bd3e7eff64226d4cc3857eec'
R0FILE='p05_full32_cartan_85_trace_first_r0-20261204-source-r0.json.gz'
CONTROL='dd7afb4a7444d2c6d008d5139c57da7fa45acf3ab629ee17efb38b9b44100768'

def bank(old):
    first=E.hash_check('p05_full32_cartan_85_joint_low_augmentation-20261204.json',old['original_receipt'])
    out=V.load_banks(first)
    r0=(P/R0FILE).read_bytes()
    assert sha256(r0).hexdigest()==R0
    data=json.loads(gzip.decompress(r0))
    assert data['binding']['saved_source_expansion']==['9']+['0']*10
    assert data['binding']['archived_basis_control']==CONTROL
    out[0]=[{(r,u,tuple(m)):F(v) for (r,u,m),v in col} for col in data['columns']]
    assert len(out[0])==11 and all(r==0 for col in out[0] for r,_,_ in col)
    # Hash bind and verify the literal advertised normalization, not the
    # old physical contraction. Earlier rows did not use any of these IDs.
    prior=E.hash_check('p05_full32_cartan_85_one_row_genuine-20261204.json',CONTROL)
    seed={(r,u,tuple(m) if isinstance(m,list) else C.mask_word(m)):F(v) for (r,u,m),v in prior['witness_source_value']}
    assert seed=={k:9*v for k,v in out[0][0].items()}
    assert all((5,0,i) in set(map(tuple,row['absent_by_proved_degree']))
               for row in old['rows'] for i in range(11))
    return out

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    old=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',BASE)
    assert len(old['rows'])==8
    po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
    Z=bank(old)
    id0=list(map(tuple,old['column_ids']))
    assert len(id0)==125
    doc=dict(schema='p05-cartan-85-complete-Laurent-continuation-v1',original_receipt=BASE,
             column_ids=id0,rows=list(old['rows']),completed_blocks=list(old['completed_blocks']),
             r0_saved_basis=R0,r0_saved_basis_named_file=R0FILE,r0_no_reconstruction=True,
             r0_structural_zeros_in_all_eight_original_rows=True,
             saved_r1_r2_basis=old['saved_bases'],
             pole_basis_receipt=K.POLE,no_previous_read_replayed=True,gate_decided=False)
    K.commit(a.out,doc)
    mb,mc=S.Meter(),S.Meter()
    try:
        with TemporaryDirectory(prefix='p05-85-Laurent-tail-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            f=M.Coefficients()
            cw,nodes,orb=W.orbit(f)
            w,wbind=C.stored_wave()
            _,P3,_=J.poles()
            t1=[L.lin(v,P3) for v in po['exact_negative_parameter_kernel']]
            co=[w,*t1]
            h=K.actual_h_functionals(f,cw,orb)
            hr=J.Reader(nodes,co)
            normal=list(map(W.normal,co))
            maker=K.compiler(mc)
            assert wbind==E.hash_check('p05_full32_cartan_85_joint_low_augmentation-20261204.json',
                                      old['original_receipt'])['physical_binding']
            for r in (1,0):
                target,meta=K.global_values(4,3,r,exe,mb)
                assert len(target)=={1:11,0:7}[r]
                given=M.Echelon()
                sites=[]
                for k,v in B.matrix(target).items():
                    if given.insert(v,len(sites)) is None:
                        sites.append(k)
                    if len(sites)==len(target):
                        break
                assert len(sites)==len(target)
                first=len(doc['rows'])
                for rr,u,mask in sites:
                    y=maker(u,mask,r)
                    dx=K.d0row(y)
                    ad={}
                    for rr0,cols in sorted(Z.items()):
                        for i,z in enumerate(cols):
                            ad[(5,rr0,i)]=sum(c*z.get(k,0) for k,c in dx.items())
                    hh=[F(0)]*3
                    for (k,i,m),c in dx.items():
                        wt=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[i]))
                        e=h.get((k-2,wt),{})
                        for j,v in enumerate(hr.ev(e,i,m,k-2)):
                            hh[j]+=c*v
                    nr=[sum(c*z.get((k,i,C.mask_word(m0)),0) for (k,i,m0),c in y.items()) for z in normal]
                    ad[('pole',0)]=hh[1]-nr[1]
                    ad[('pole',1)]=hh[2]-nr[2]
                    assert len(ad)==36
                    doc['rows'].append(dict(target_coordinate=(3,rr,u,mask),
                        nonzero_left=[(k,str(ad[k])) for k in id0 if ad.get(k)],
                        absent_by_proved_degree=[k for k in id0 if k not in ad],
                        target=str(nr[0]-hh[0]),evaluated_left_columns=36))
                    mat=[]
                    for row in doc['rows']:
                        z={tuple(k):x for k,x in row['nonzero_left']}
                        mat.append([z.get(k,'0') for k in id0]+[row['target']])
                    result=K.kernel_ids(mat,id0)
                    doc['linear_comparison']=result
                    doc.update(new_target_basis_work=mb.work,new_contraction_work=mc.work+hr.work)
                    if mb.work+mc.work+hr.work>K.CAP:
                        raise S.Bound(('combined guard',mb.work,mc.work,hr.work))
                    K.commit(a.out,doc)
                    if result['rank']<result['augmented_rank']:
                        left={i:{j:F(v[i]) for j,v in enumerate(mat) if F(v[i])} for i in range(len(id0))}
                        _,ker=cl.exact_kernel(left,len(mat))
                        d=next(z for z in ker if sum(F(v[-1])*c for v,c in zip(mat,z)))
                        y=[sum(F(v[i])*c for v,c in zip(mat,d)) for i in range(126)]
                        assert not any(y[:-1]) and y[-1]
                        doc.update(gate_decided=True,separator=dict(coefficients=d,
                                            target=str(y[-1]),all_125_columns_checked=True))
                        break
                if len(doc['rows'])==first+len(target):
                    doc['completed_blocks'].append(dict(total_count=3,lambda_radical_degree=r,
                                    independent_rows=len(target),target_basis_meta=meta))
                K.commit(a.out,doc)
                if doc['gate_decided']:
                    break
            if not doc['gate_decided']:
                doc['all_Laurent_order_minus_one_coordinates_complete']=True
                doc['next_block']='remaining constant-order count-five blocks; require count-seven regular source banks and first coefficient-graph jet'
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as e:
        doc['measured_blocker']=list(e.args)
    doc.update(elapsed=monotonic()-t,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    K.commit(a.out,doc)

if __name__=='__main__':
    main()
