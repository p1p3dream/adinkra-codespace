#!/usr/bin/env python3
"""Cost and read one distinct Weyl frame on the remaining Schur direction."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from shutil import copy2
from subprocess import CalledProcessError
from tarfile import open as taropen
from tempfile import mkdtemp
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    A,B,N,P,Q,J,ERRORS,Dual,compress,inputs,load,fold,projection_form,WeylFrame,
    inventory,B8,weyl,measure,INVENTORY)
from p05_full32_metric_d9_compact_eval_basis import solver


def cubic_check(f):
    """Certify the same literal gamma trace is onto V tensor S in char zero."""
    rr={}
    leading=[]
    gm=[[(mu,int(g[i,j])) for mu,g in enumerate(f.F.Qgamma) if g[i,j]]
        for i,j in combinations_with_replacement(range(32),2)]
    gm=dict(zip(combinations_with_replacement(range(32),2),gm,strict=True))
    for t in combinations_with_replacement(range(32),3):
        row={}
        for i,j in combinations(range(3),2):
            for mu,c in gm[t[i],t[j]]:
                Q.B.push(row,32*mu+t[3-i-j],c)
        while row:
            k=min(row)
            c=row[k]
            if k in rr:
                for u,a in rr[k].items():Q.B.push(row,u,-c*a)
            else:
                inv=pow(c,-1,P)
                rr[k]={j:a*inv%P for j,a in row.items()}
                leading.append((t,k,c))
                break
        if len(rr)==352:break
    assert len(rr)==352
    M=np.zeros((352,352),dtype=np.int64)
    for p,t in enumerate(q[0] for q in leading):
        for i,j in combinations(range(3),2):
            for mu,c in gm[t[i],t[j]]:M[32*mu+t[3-i-j],p]+=c
    det=J.determinant(M,P)
    assert det and det==J.determinant(M[[k for _,k,_ in leading]],P)*(
        -1 if sum(a[1]>b[1] for a,b in combinations(leading,2))%2 else 1)%P
    return dict(symmetric_triples=5984,vector_spinor_rows=352,rank=352,determinant=det,
                pivot_triples=[t for t,_,_ in leading],rank_computation='literal WeylFrame.F.Qgamma')


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('crosses',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    pre=A.load(x.crosses)
    _,_,_,W,rho,raw,piv,_,K,_=load()
    mat=np.array([pre['axes']['81']['values'],pre['archived_82'],pre['axes']['83']['values']],dtype=np.int64)
    assert np.array_equal(rho,pre['pre_weyl_target'])
    assert J.determinant(mat[:2],P)*16507%P==pre['all_natural_subminors']['81']['unit']==62750
    alpha=mat[2]@Q.T.inverse(mat[:2])%P
    ell=(W[2]-alpha@W[:2])%P
    assert not (ell@K%P).any() and not ((mat[2]-alpha@mat[:2])%P).any()
    y=int((rho[2]-alpha@rho[:2])%P)
    assert y==pre['all_natural_subminors']['81']['remaining_residue']==34630
    words,_=inputs()
    wl=[words[i] for i in range(42,84)]
    out=dict(schema='p05-d9-panel83-weyl-finish-v1',carry=pre['carry'],crosses=N.W.digest(x.crosses),
             prime=P,cap=Q.CAP,old_unit=62750,remaining_row=83,eliminated_rows=[81,82],
             elimination_coefficients=alpha.tolist(),functional=ell.tolist(),target_residue=y,
             no_old_row_or_source_or_top_replay=True,preflight=[])
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        tmp.replace(x.out)
    save()
    stage='literal cubic trace'
    try:
        ff=WeylFrame()
        out['cubic_trace_unit']=cubic_check(ff)
        stage='cost distinct high Weyl slices'
        p0=Q.packets(ff,True,wl)+Q.packets(ff,False,wl)
        pp=fold(p0,ell,0)
        for q in A.load(INVENTORY)['inventory']:
            h=tuple(q['highest_weight'])
            if h[0]!=4 or h[1]<=1:continue
            w0=B8.ew(tuple(2*a for a in h))
            n=sum(len(ff.poly.get(w0-v,())) for v in ff.geo['vweights'])
            if n>13000:continue
            uv=sum(B8.weight_multiplicity(h,p[2])*(len(p[3])+len(p[4])) for p in pp)
            if uv:out['preflight'].append(dict(**q,highest=''.join(map(str,h)),literal_right_slice=n,packet_proxy=uv))
        out['preflight'].sort(key=lambda q:(q['packet_proxy'],q['literal_right_slice'],q['highest']))
        save()
        stage='bind cheapest distinct Weyl frame'
        q=out['preflight'][0]
        h=tuple(q['highest_weight'])
        label=q['highest']
        assert q['left_multiplicity']==1
        out['selected']=q
        root=Path(mkdtemp(prefix='p05-panel83-weyl-binding-'))
        copy2(solver(root),root/'solve')
        dest=root/label
        dest.mkdir()
        rd=Dual(wl,W,lambda _:None,check_left=False).reader
        try:
            tf,lo,_,n=rd.high('symmetric_traceless',label)
            assert tf.F.up==ff.F.up and tf.F.down==ff.F.down and len(lo)==1
            out['left']=dict(reused=n['E'])
        except (KeyError,StopIteration):
            lo,n=B8.highest(ff,h,1,False,dest)
            out['left']=n
        stage='literal right highest system'
        save()
        hc=B8.ew(tuple(2*a for a in h))
        assert all(sum(Q.WW[i] for i in Q.T.subsets(e))==hc for e in lo[0])
        for m in ff.F.up:
            z={}
            for e,c0 in lo[0].items():
                for j,b0 in Q.B.B.ext_act(e,m).items():Q.B.push(z,j,c0*b0)
            assert not z
        ri,n=B8.highest(ff,h,q['right_multiplicity'],True,dest)
        assert n['weight_size']==q['literal_right_slice'] and n['weight_size']-n['rank']==q['right_multiplicity']
        r,nm=B8.orthogonal_highs(ff,ri)
        nu=[projection_form(ff,v,weyl(ff,v)) for v in r]
        assert nu==nm['unit_pivots'] and all(nu)
        out.update(right_highest=n,normalization=nm,norms=nu,polarization=ff.defining)
        archive=x.out.with_name(x.out.stem+'-binding.tgz')
        with taropen(archive,'w:gz') as tf:
            for f in sorted(dest.glob('*')):tf.add(f,arcname=str(f.relative_to(root)))
            tf.add(root/'compact.cpp',arcname='compact.cpp')
        out['binding_sha256']=N.W.digest(archive)
        ids=[('weyl',label,0,j,'full') for j in range(len(r))]
        assert all(k not in piv and k not in raw for k in ids)
        stage='read only remaining functional'
        a={}
        out.update(ids=ids,axis=a)
        measure(ff,p0,ell,h,lo[0],r,nu,ids,a,save,x.out.with_name(x.out.stem+'-dots.json'))
        if 'values' in a:
            good=next((j for j,v in enumerate(a['values']) if v),None)
            if good is not None:
                v=a['values'][good]
                coef=y*pow(v,-1,P)%P
                assert v*coef%P==y
                out['natural_84_minor']=dict(rows=[0,83],closed_integer_interval=True,
                    additional_id=ids[good],reduced_column=v,determinant=62750*v%P,
                    reduced_target_coefficient=coef,full_literal_84_carry_materialized=False)
    except (*ERRORS,CalledProcessError) as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
