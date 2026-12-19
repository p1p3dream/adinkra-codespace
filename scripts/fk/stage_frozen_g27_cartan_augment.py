#!/usr/bin/env python3
"""Join the literal H+1 and H+3 frame on the deficient grade-27 sectors."""
import argparse
from collections import Counter, defaultdict
from ctypes import CDLL, c_int, c_long, c_uint32, c_ulong, c_void_p
import hashlib
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_Cartan_actual_canary import (
    add, eigenspaces, input_cols, H3_index, raw_expand, target_cartan_action, wedge,
)
from check_frozen_g27_cartan_rank_dimensions import actual_fock, exterior, nsum, plus, prodchar, S, symmetric, V
from check_frozen_g29_high_head import ACT, left
from check_frozen_null_socle_source_preimage import PLAN_SHA, ds, get_chart, templates
from check_frozen_null_source_high_grades import FORMS, TRANS
from evaluate_frozen_null_next_frame_potentials import action
from check_frozen_flat_a3_injectivity import accum, axpy
from run_g27_cartan_stonkbot import publish
from stage_frozen_g27_compact_Cartan_blocks import dual, output_projections, vector_basis
from verify_descendant_prolongation_certificate import sha

RAD=[sum(1<<j for j in q) for k in range(4) for q in combinations(range(16),k)]
RADNUM={m:i for i,m in enumerate(RAD)}
RAD_OUT=RAD+[sum(1<<j for j in q) for q in combinations(range(16),4)]
RADOUTNUM={m:i for i,m in enumerate(RAD_OUT)}


def source_cols(w,C,H,R,p,missing):
    by_f=defaultdict(list)
    for m,u in C.items(): by_f[u].append(m)
    out=[]
    for t in combinations(range(16),missing):
        rw=nsum([R[j][0] for j in t])
        cont=[]
        for hw,hx in H:
            v=tuple(a-b-c for a,b,c in zip(w,rw,hw,strict=True))
            cont.extend((hx,m) for m in by_f.get(v,()))
        if cont:
            rc={0:1}
            for j in t: rc=wedge(rc,R[j][1],p)
            out.extend((h,rc,m) for h,m in cont)
    return out


def H1_coords(cl,H,p,imag):
    chart=get_chart(cl,1)
    assert [r[1][0][:2] for r in chart]==[(v,s) for v in TRANS for s in range(16)]
    return [(plus(w,u),{(a-2)*16+s:x*y%p for a,x in v.items() for s,y in h.items()})
            for w,v in vector_basis(p,imag) for u,h in H]


def useful_rows(cl,metric,A,h,p,boost):
    """Stack kernel-equivalent rows, omitting established gradients."""
    t,u=defaultdict(dict),defaultdict(dict)
    g=cl['gamma_columns']; ci=cl['C_inverse_columns']
    half=pow(2,-1,p)
    mrows={tuple(metric['h_component_labels'][k]):q for k,q in h.items()}
    hh={(2,v):mrows[v] for v in FORMS} if boost==1 else {}
    cp={}
    for axes in combinations(TRANS,2):
        q=sum(1<<z for z in axes)
        a,b=[A.get(q|i,{}) for i in (2,1)]
        diff=axpy(dict(a),b,-1)
        if boost==1:
            assert diff and all((w>>16).bit_count()==3 for _,w in diff)
            cp[3,q]=diff
        else:
            assert not diff
        avg=axpy(dict(a),b)
        for d in range(16,32):
            nd,sg=ci[d]
            p0,s0=g[0][nd]
            assert (p0,s0)==tuple(g[1][nd])
            for j,k,sn in ((axes[0],axes[1],1),(axes[1],axes[0],-1)):
                dest,s=g[j][p0]
                for (src,v),c in avg.items():
                    got=left(d,v)
                    if got is not None:
                        word,sgn=got
                        accum(u[1,(k,dest)],(src,word),-2*s*sg*s0*sn*c*sgn*half)
    for k,terms in A.items():
        if k&3 in (0,3):t[0,k]=terms
    out={k:v for k,v in {**t,**u,**cp,**hh}.items() if v}
    for (kind,key),entries in out.items():
        count=(3 if boost==1 else 4)-(1,1,2,0)[kind]
        assert all((q>>16).bit_count()==count for _,q in entries),(boost,kind,key)
        assert all((q&ACT).bit_count()<=2 for _,q in entries)
    return out


def expanded_projections(cl,fock,p,imag,w,H,R):
    proj,n=output_projections(cl,fock,p,imag,w,H,R)
    rtb_proj=n
    F=defaultdict(list)
    for m,v in fock.items():F[v].append(m)
    Vd=dual(vector_basis(p,imag),p)
    Rd=dual(R,p)
    r2=[]
    for (a,rd),(b,sd) in combinations(Rd,2):
        d={}
        for i,x in rd.items():
            for j,y in sd.items():
                if i!=j:add(d,(1<<i)|(1<<j),x*y*(-1)**(int(i>j)+i+j),p)
        r2.append((plus(a,b),d))
    for (a,vd),(b,wd) in combinations_with_replacement(Vd,2):
        v={}
        for i,x in vd.items():
            for j,y in wd.items():add(v,tuple(sorted((i,j))),x*y,p)
        vv=plus(a,b)
        for z,rd in r2:
            weight=tuple(t-q-r for t,q,r in zip(w,vv,z,strict=True))
            for f in F.get(weight,()):
                for k,x in v.items():
                    for rm,y in rd.items():proj[2,k,rm,f].append((n,x*y%p))
                n+=1
    mrows=n-rtb_proj
    for (a,vd),(b,wd) in combinations(Vd,2):
        v=wedge({1<<i:x for i,x in vd.items()},wd,p)
        weight=tuple(t-q-r for t,q,r in zip(w,a,b,strict=True))
        for f in F.get(weight,()):
            for k,x in v.items():proj[3,k,0,f].append((n,x%p))
            n+=1
    out={(typ,geo,(rm if typ>=2 else 1<<rm),f):terms for (typ,geo,rm,f),terms in proj.items()}
    return out,n,mrows,n-rtb_proj-mrows


def prepare(rows,geo,prime,imag):
    gi={k:i for i,k in enumerate(geo)}
    banks=defaultdict(list)
    active=sorted({q&ACT for terms in rows.values() for _,q in terms})
    ai={m:i for i,m in enumerate(active)}
    for k,v in rows.items():
        for (src,w),x in v.items():
            if x%prime:banks[src,RADNUM[w>>16]].append((gi[k],ai[w&ACT],x%prime))
    terms=[]; offs=[0]
    for src in range(144):
        for i in range(len(RAD)):
            terms.extend(banks.get((src,i),()))
            offs.append(len(terms))
    A=[action(ds(m)) for m in active]
    ff=np.array([r for r,_,_ in A],dtype=np.uint8)
    vv=np.array([(r+imag*s)%prime for _,r,s in A],dtype=np.uint16)
    return np.asarray(offs,dtype=np.uint32),np.asarray(terms,dtype=np.int32),ff,vv


def project_ready(geo,proj):
    gi={k:i for i,k in enumerate(geo)}
    g_missing=np.asarray([(1,1,2,0)[k] for k,q in geo],dtype=np.uint8)
    base=[0]
    for n in g_missing:base.append(base[-1]+(1,17,137)[n]*256)
    rows=np.zeros(base[-1]+1,dtype=np.uint32)
    def encode(item):
        typ,q,rm,f=item
        return base[gi[typ,q]]+RADNUM[rm]*256+f
    pairs=[]
    for key,v in sorted(proj.items(),key=lambda item:encode(item[0])):
        rows[1+encode(key)]=len(v)
        pairs.extend(v)
    np.cumsum(rows,out=rows)
    return g_missing,np.asarray(base[:-1],dtype=np.uint32),rows,np.asarray(pairs,dtype=np.int32)


def native(X,prep,proj,m,p,missing,library,rad_out=RAD_OUT):
    inp=[];offs=[0];focks=[]
    for h,rm,f in X:
        inp.extend((i,z,x*y%p) for i,x in h.items() for z,y in rm.items() if x*y%p)
        offs.append(len(inp));focks.append(f)
    ix=np.full(65536,65535,dtype=np.uint16)
    assert len(rad_out)<np.iinfo(np.uint16).max
    ix[rad_out]=np.arange(len(rad_out),dtype=np.uint16)
    io=np.asarray(offs,dtype=np.uint32)
    ins=np.asarray(inp,dtype=np.int32)
    f=np.asarray(focks,dtype=np.uint8)
    bo,b,ff,q=prep
    out=np.zeros((len(X),m),dtype=np.uint16)
    assert len(proj) in (4,6)
    dll=CDLL(str(library))
    fn=dll.frozen_g27_cartan_augment_compact if len(proj)==6 else dll.frozen_g27_cartan_augment
    fn.argtypes=[c_uint32]*4+[c_void_p]*(9+len(proj))
    fn.restype=c_int
    rc=fn(p,len(X),m,missing,*(a.ctypes.data for a in (io,ins,f,bo,b,ix,*proj[:4],ff,q,out,*proj[4:])))
    assert not rc,rc
    return out


def independent(x,rows,proj,p,imag):
    # Left-multiply physical (not dual) radical words one derivative at a time.
    from solve_descendant_reduced_null_module import derivative,mul
    h,rm,f=x
    vals={}
    for a,b in h.items():
        for mask,c in rm.items():
            s=(-1)**sum(j for j in range(16) if mask>>j&1)
            add(vals,(a,65535^mask),s*b*c,p)
    raw={}
    for (kind,geo),terms in rows.items():
        for (a,w),coef in terms.items():
            if a not in h:continue
            seq=ds(w&ACT)
            y=f
            for j in seq:y^=1<<(j//2)
            g=(1,0);r=y
            for j in seq:
                r,q=derivative(j,r);g=mul(g,q)
            assert r==f
            ev=g[0]+imag*g[1]
            for (k,start),c in vals.items():
                if k!=a:continue
                rad=w>>16
                z=start;s=1
                for j in range(16):
                    if rad>>j&1:
                        if z>>j&1:
                            s=0
                            break
                        s*=(-1)**((z&((1<<j)-1)).bit_count()+y.bit_count())
                        z^=1<<j
                if s:add(raw,(kind,geo,65535^z,y),coef*c*ev*s,p)
    out={}
    for k,v in raw.items():
        for l,b in proj.get(k,()):
            add(out,l,v*b,p)
    return raw,out


def verify_joined_weight(raw,w,cartan,fock,p,imag):
    for j,(a,b,G,R) in enumerate(cartan):
        out={}
        def vec(i):
            return (b,-2) if i==a else (a,2) if i==b else (i,0)
        for (kind,g,r,m),v in raw.items():
            add(out,(kind,g,r,m),v*imag*fock[m][j],p)
            for k in range(16):
                if not r>>k&1:continue
                z,sign=R[k]
                if r>>z&1:continue
                lo,hi=sorted((z,k))
                between=r&((1<<hi)-(1<<(lo+1)))
                add(out,(kind,g,r^(1<<z)^(1<<k),m),v*sign*(-1)**between.bit_count(),p)
            if kind in (0,3):
                if bool(g>>a&1)!=bool(g>>b&1):
                    add(out,(kind,g^(1<<a)^(1<<b),r,m),2*v*(1 if g>>b&1 else -1),p)
            elif kind==1:
                i,s=g
                k,q=vec(i)
                t,z=G[s]
                if q:add(out,(kind,(k,s),r,m),q*v,p)
                add(out,(kind,(i,t),r,m),z*v,p)
            else:
                i,k=g
                for x,y in ((i,k),(k,i)) if i!=k else ((i,k),):
                    z,q=vec(x)
                    if q and z<=y:add(out,(kind,(z,y),r,m),q*v,p)
                    z,q=vec(y)
                    if q and x<=z:add(out,(kind,(x,z),r,m),q*v,p)
        expected={k:v*imag*w[j]%p for k,v in raw.items() if v*imag*w[j]%p}
        assert out==expected,(w,j,len(out),len(expected),list(set(out)^set(expected))[:3])


def exact_top_pivots(X,proj,top,geo,W,w,n,p,lib,flint,cache):
    group=defaultdict(list)
    for j,(_,_,f) in enumerate(X):
        group[f].append(j)
    hit=defaultdict(dict)
    for k,value in proj.items():
        if k[0]>=2:hit[k[3]][k]=value
    assert all(f in group for f in hit)
    res=[]
    for f,rows in hit.items():
        width=sorted({i for v in rows.values() for i,_ in v})
        key=tuple(x-y for x,y in zip(w,W[f],strict=True))
        ids=group[f]
        if key not in cache:
            index={a:j for j,a in enumerate(width)}
            local={k:[(index[r],c) for r,c in vals] for k,vals in rows.items()}
            A=native([X[j] for j in ids],top,project_ready(geo,local),len(width),p,3,lib)
            choices=np.empty(len(width),dtype=np.int64)
            count=flint(A.ctypes.data,*A.shape,p,choices.ctypes.data)
            assert count==len(width),(w,f,count,len(width))
            cache[key]=(len(width),len(ids),choices.tolist())
        m,k,keep=cache[key]
        assert (m,k)==(len(width),len(ids))
        res.extend(ids[j] for j in keep)
    assert len(res)==len(set(res))==n,(w,len(res),n)
    return sorted(res)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('results','native','stage','manifest'):
        ap.add_argument(k,type=Path)
    ap.add_argument('--weight',nargs=4,type=int)
    ap.add_argument('--prime',type=int,choices=(257,509,1021),default=257)
    ap.add_argument('--count',type=int,default=13)
    ap.add_argument('--oversample',type=float,default=2.0)
    ap.add_argument('--canary',action='store_true')
    ap.add_argument('--top-pivots',type=Path)
    a=ap.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    d=a.results/'physical-dual-typed-first-local-gauge-20261119'
    fs={'clifford':mt/'null-clifford-section-complete-fixture.json',
        'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin',
        'H3_rank':d/'frozen-null-g27-Cartan-H3-all45-mod257.json',
        'H1_lift':d/'frozen-null-g27-deficit-fill-formal.json'}
    cl,metric,high=(json.loads(fs[k].read_bytes()) for k in ('clifford','metric','H3_rank'))
    plan=fs['A3_plan'].read_bytes();assert sha(fs['A3_plan'])==PLAN_SHA
    p=a.prime;imag=next(i for i in range(1,p) if i*i%p==p-1)
    W=actual_fock(cl); FW=Counter(W.values())
    cartan=target_cartan_action(cl)
    H=eigenspaces(cl,0,p,imag); R=eigenspaces(cl,16,p,imag)
    H1=H1_coords(cl,H,p,imag)
    head=prodchar(prodchar(symmetric(V,2),exterior(S,2))+exterior(V,2),FW)
    fill=prodchar(Counter(S),FW)
    H1_cap=prodchar(prodchar(prodchar(Counter(V),Counter(S)),exterior(S,3)),FW)
    print('building literal H+1 and H+3 operators',flush=True)
    _,h1,_,A1=templates(cl,metric,plan,1,active_only=False)
    _,h3,_,A3=templates(cl,metric,plan,3,active_only=False)
    rows1=useful_rows(cl,metric,A1,h1,p,1)
    rows3=useful_rows(cl,metric,A3,h3,p,3)
    idx=H3_index(A3,cl)
    geo=sorted(set(rows1)|set(rows3)); assert len(geo)==318
    B=[prepare(r,geo,p,imag) for r in (rows1,rows3)]
    top_cache={}
    if a.top_pivots is not None:
        metric_pivots=CDLL(str(a.top_pivots)).frozen_g27_metric_pivots
        metric_pivots.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p]
        metric_pivots.restype=c_long
        top=prepare({k:r for k,r in rows1.items() if k[0]>=2},geo,p,imag)
    print('literal frame operators ready',tuple(sum(len(q) for q in r.values()) for r in (rows1,rows3)),flush=True)
    a.stage.mkdir(parents=True,exist_ok=True)
    blocks=[]
    todo=[b for b in high['blocks'] if b['target_rows']>b['rank_lower_bound']]
    if a.weight is not None:todo=[b for b in todo if b['doubled_weight']==a.weight]
    assert todo
    for b in todo[:a.count]:
        w=tuple(b['doubled_weight'])
        js=np.random.default_rng(3337424)
        proj,m,hcount,ccount=expanded_projections(cl,W,p,imag,w,H,R)
        assert hcount+ccount==head[w],(w,hcount,ccount,head[w])
        proj2=project_ready(geo,proj)
        X=source_cols(w,W,H1,R,p,3); Y=input_cols(w,W,H,R,p)
        assert (len(X),len(Y))==(H1_cap[w],b['source_columns'])
        target=b['target_rows']+head[w]+fill[w]
        k1=min(len(X),int(a.oversample*(hcount+ccount+fill[w]+b['target_rows']-b['rank_lower_bound']))+128)
        k3=min(len(Y),int(a.oversample*b['target_rows'])+128)
        if a.top_pivots is not None:
            s1=exact_top_pivots(X,proj,top,geo,W,w,hcount+ccount,p,a.native,metric_pivots,top_cache)
            nhead=len(s1)
            rest=np.setdiff1d(np.arange(len(X)),s1,assume_unique=True)
            # The complete high frame is cheap compared with an uncompressed
            # low frame. Only the latter needs span-aware sampling.
            n_extra=min(len(rest),max(1536,int(12*(fill[w]+b['target_rows']-b['rank_lower_bound']))))
            s1=sorted(s1+js.choice(rest,n_extra,replace=False).tolist())
            s3=list(range(len(Y)))
            k1,k3=len(s1),len(s3)
            print(w,'exact top pivots',nhead,'extra H1',n_extra,flush=True)
        else:
            s1=sorted(js.choice(len(X),k1,replace=False).tolist())
            s3=sorted(js.choice(len(Y),k3,replace=False).tolist())
        E=[native([u[z] for z in s],prep,proj2,m,p,k,a.native) for u,s,prep,k in (
            (X,s1,B[0],3),(Y,s3,B[1],4))]
        if a.canary:
            for U,s,M,rows in ((X,s1,E[0],rows1),(Y,s3,E[1],rows3)):
                for j in sorted(set(map(int,js.choice(len(s),min(10,len(s)),replace=False)))):
                    raw,q=independent(U[s[j]],rows,proj,p,imag)
                    assert q=={int(i):int(M[j,i]) for i in np.flatnonzero(M[j])},(w,j)
                    verify_joined_weight(raw,w,cartan,W,p,imag)
            for j in sorted(set(map(int,js.choice(len(s3),min(10,len(s3)),replace=False)))):
                q=raw_expand(*Y[s3[j]],idx,p,imag)
                e={}
                for (typ,k,rm,f),v in q.items():
                    for j2,c in proj.get((typ,k,1<<rm,f),()):
                        add(e,j2,v*c*(-1)**f.bit_count(),p)
                assert e=={int(i):int(E[1][j,i]) for i in np.flatnonzero(E[1][j])},(w,j)
        M=np.concatenate(E,axis=0).T.copy(order='C')
        assert M.shape==(m,k1+k3)
        name='w-'+'_'.join(map(str,w))+'.npy'
        np.save(a.stage/name,M,allow_pickle=False)
        data={'doubled_weight':w,'orbit':b['orbit'],'target_rows':target,'projection_rows':m,
              'source_columns':k1+k3,'sample_columns_H1_H3':[k1,k3],
              'unsampled_columns_H1_H3':[len(X),len(Y)],
              'exact_metric_and_Cprime_rows':int(head[w]),'outside_H3_T_b_rows':int(fill[w]),
              'old_H3_joint_rank_at_mod257':b['rank_lower_bound'],'old_H3_target_rows':b['target_rows'],
              'rank_lower_bound':None,'canary':a.canary,'residue_dtype':'uint16',
              'H1_top_pivot_basis_included':a.top_pivots is not None,
              'sample_index_sha256_H1_H3':[hashlib.sha256(np.asarray(s,dtype='<i4').tobytes()).hexdigest()
                                           for s in (s1,s3)],
              'residue_matrix_sha256':hashlib.sha256(memoryview(M)).hexdigest()}
        blocks.append(data)
        publish(a.manifest,{'schema':'11d-frozen-grade27-augmented-Cartan-matrix-v1','prime':p,
                            'inputs':{k:sha(v) for k,v in fs.items()},'blocks':blocks})
        print(w,M.shape,target,(k1,k3),flush=True)


if __name__=='__main__':
    main()
