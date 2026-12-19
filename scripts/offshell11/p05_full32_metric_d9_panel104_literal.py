#!/usr/bin/env python3
"""Historical literal materializer. The af6947ef input is withdrawn."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from tarfile import open as taropen
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel100_103_two_functionals import (
    A, DOC, P, Q, J, N, Dual, WeylFrame, context, measure, graph, compress,
    LiteralWeyl, projection_form, weyl, ERRORS, d9, sha, L, AUDIT, CARRY100, CROSS100,
)
from p05_full32_metric_d9_panel88_weyl_materialize import rebind

TWO='af6947ef9c2a474f7ea442836ca13743839b31c1c4ba77ef4e75c6bb6090a109'
IDS=[('weyl','41111',0,1),('weyl','42200',0,1),
     ('symmetric_traceless','21111',0,3),('symmetric_traceless','21111',0,4)]


def byrow(pk):
    out=defaultdict(list)
    for i,*t in pk:
        out[i].append((0,*t))
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('projected',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    if sha(args.projected)==TWO:
        p.error('This projection is superseded by the literal offset audit. Do not replay.')
    assert not args.out.exists()
    t0=monotonic()
    assert sha(args.projected)==TWO
    q=A.load(args.projected)
    prior=d9('panel100_103_weyl_roster_audit')
    assert sha(prior)==q['parent_audit']==AUDIT
    ax=A.load(prior)
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,y,rows,wr,tops,piv,raw,R,E,U,T,_,W,C,r=context(carry,100)
    assert Q.P==65521 and Q.B.I==24297 and Q.B.I**2%P==P-1
    assert q['full_rank_four'] and q['target_membership'] and q['projected_rank']==q['augmented_rank']==4
    ids=list(map(tuple,ax['pivot_ids']+q['independent_ids']))
    assert ids==IDS and not set(ids)&set(tops+piv)
    vw=np.array([a['vector'] for a in ax['tested'] if tuple(a['id']) in ids],dtype=np.int64).T
    Qs=np.asarray(q['quotient_matrix'],dtype=np.int64)
    assert J.determinant(Qs,P)==13939 and not (L@vw%P).any()
    assert (Q.T.inverse(Qs)@(L@r)%P).tolist()==[7737,14860]
    out=dict(schema='p05-d9-literal-natural104-fixed-pair-v1',prior=CARRY100,cross=CROSS100,
             old_projected_audit=AUDIT,two_functionals=TWO,prime=P,gaussian_i=24297,
             cap=Q.CAP,ids=ids,groups=[],preserved_selected_cells=400,rows=list(range(104)),
             old_unit=5055,projected_quotient_determinant=13939,predicted_schur_determinant=53347,
             predicted_natural_determinant=50170,verified=False)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=args.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(args.out)
    save()
    wf=WeylFrame()
    wl=[words[i] for i in wr]
    rd=Dual(wl,W,lambda _:None,check_left=False).reader
    sframe,sleft,sright,sproof=rd.high('symmetric_traceless','21111')
    exacttop=d9('panel100_103_weyl_roster')
    old0=A.load(exacttop)
    src=A.load(args.projected)
    smeta=next(d for d in src['preflight'] if d['ids'] and list(ids[2]) in d['ids'])
    assert smeta['type']=='symmetric_traceless' and smeta['mode']=='direct'
    sgroup=src['groups'][0]
    assert sproof==sgroup['normalization']
    chart=DOC/'p05_full32_metric_top_chart-20261203.json'
    ctl=LiteralWeyl(wf)
    up=byrow(ctl.packets(A.load(chart)['chart_rows'],range(42))[0])
    low=byrow(N.E.packets(wf,wl))
    slow=byrow(N.E.packets(sframe,wl))
    it,ip,tt,topref=N.top_system()
    assert [it[j] for j in ip]==tops and sha(chart)==out.get('literal_top_chart',sha(chart))
    out.update(literal_top_chart=sha(chart),archived_top_bank=topref)
    upper,lower={},{}
    stage='native normalization'
    try:
        for lab,cids in (('21111',ids[2:]),('41111',ids[:1]),('42200',ids[1:2])):
            h=tuple(map(int,lab))
            if lab=='21111':
                f,le,vr=sframe,sleft,sright
                norm=[projection_form(f,v,weyl(f,v)) for v in vr]
                b=smeta['binding']
                assert [norm[k[3]] for k in cids]==[28819,7754]
                assert b['left_minor'] and b['right_minor']
                proof=b
                # Preserve the inputs and outputs for the exact highest lifts.
                paths=next(x.parent for x in Path('/tmp').glob('p05*/21111/E-highest.out')
                           if sha(x)==b['left'] and x.with_name('R-highest.out').exists()
                           and sha(x.with_name('R-highest.out'))==b['right'])
                ar=args.out.with_name(args.out.stem+'-21111-binding.tgz')
                with taropen(ar,'w:gz') as t:
                    for side in ('E','R'):
                        for ext in ('in','out'):
                            z=paths/f'{side}-highest.{ext}'
                            t.add(z,arcname=f'{lab}/{z.name}')
                proof=dict(**proof,local_bundle=sha(ar),
                           input_sha256={side:sha(paths/f'{side}-highest.in') for side in ('E','R')})
                for k in cids:
                    upper[k]=(U@tt[:,it.index(k)]%P).tolist()
            else:
                f=wf
                fp=exacttop.with_name(old0['binding_origins'][lab])
                orig=A.load(fp)
                assert sha(fp)==old0['native_frames'][lab]['sha256']
                h,le,vr,norm=rebind(f,rd,orig,lab,binding_stem=fp)
                proof=next(k for k in orig['new_bindings'] if k['highest']==lab).copy()
                proof.update(origin=fp.name,origin_sha256=sha(fp))
            g=dict(highest=lab,ids=cids,native_norms=[norm[k[3]] for k in cids],provenance=proof,entries=[])
            out['groups'].append(g)
            hv=[vr[k[3]] for k in cids]
            norms=g['native_norms']
            cache={}
            save()
            def read(i,packet,use,tag):
                nonlocal stage
                stage=(lab,i,tag)
                a=dict(row=i,ids=[cids[z] for z in use])
                g['entries'].append(a)
                p,src=compress(fold_local(packet),h,emit=True,nrows=1,work_cap=Q.CAP)
                sig=p['compressed_packet_digest']
                key=(sig,tuple(use))
                if key in cache:
                    prev,val=cache[key]
                    a.update(values=val,reused_identical_packet=prev,packet_sha256=sig)
                elif not src:
                    a.update(values=[0]*len(use),empty_weight_support=True,packet_sha256=sig,
                             charged=sum(p['arithmetic_work']))
                else:
                    pk=[(0,w,w,dict(z),dict(e[0]),()) for w,z,e in src]
                    pl=Q.FactoredPlan(f,h,{t[2] for t in pk})
                    gr=graph(pl,pk)
                    measure(f,packet,[1],h,le[0],[hv[j] for j in use],[norms[j] for j in use],a['ids'],
                            a,save,args.out.with_name(args.out.stem+f'-{lab}-row{i}-dots.json'),
                            prepared=(p,pk,pl,gr))
                    if 'values' not in a:
                        raise RuntimeError(a.get('blocker'))
                    cache[key]=(i,a['values'])
                save()
                return a['values']
            if lab!='21111':
                vv=[read(i,up[i],list(range(len(cids))),'upper') for i in range(42)]
                for k,v in zip(cids,np.asarray(vv).T,strict=True):
                    upper[k]=v.tolist()
            g['archived_lower_cells']=[]
            vv=[(raw.get(k,[])+[None]*len(wl))[:len(wl)] for k in cids]
            for i,j in enumerate(wr):
                use=[z for z in range(len(cids)) if vv[z][i] is None]
                g['archived_lower_cells'].extend([j,cids[z],vv[z][i]] for z in range(len(cids)) if z not in use)
                if use:
                    vs=read(j,(slow if lab=='21111' else low)[i],use,'lower')
                    for z,v in zip(use,vs,strict=True):
                        vv[z][i]=v
            lower.update(zip(cids,vv,strict=True))
            save()
        D=np.asarray([lower[k] for k in ids],dtype=np.int64).T
        X=np.asarray([upper[k] for k in ids],dtype=np.int64).T
        T1=Q.T.inverse(U)@X%P
        V=W@(D-R@T1)%P
        assert np.array_equal(vw,V[:,:2])
        assert np.array_equal(L@V[:,2:]%P,Qs)
        assert J.determinant(V,P)==53347
        M=np.block([[U,U@T%P,X],[R,E,D]])
        assert M.shape==(104,104)
        v=Q.T.inverse(M)@y[:104]%P
        prod=M@v%P
        assert np.array_equal(prod,y[:104])
        assert J.determinant(M,P)==50170 and v[-2:].tolist()==[7737,14860]
        assert np.array_equal(V@v[-4:]%P,r)
        stage='independent retained checksums'
        out.update(verified=True,natural_determinant=50170,schur_determinant=53347,
                   new_schur_matrix=V.tolist(),raw_new_top=X.tolist(),raw_new_lower=D.tolist(),
                   btop=v[:42].tolist(),kernel_coefficients=v[42:].tolist(),new_coefficients=v[-4:].tolist(),
                   raw_matrix_natural=M.tolist(),raw_generator_ids=tops+piv+ids,
                   verified_product=prod.tolist(),target=y[:104].tolist(),
                   original_selected_columns_untouched=True,literal_new_bottom_not_recovered_from_projection=True)
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


def fold_local(packet):
    from p05_full32_metric_d9_momentum_orbit_schur import fold
    return fold(packet,[1],0)


if __name__=='__main__':
    main()
