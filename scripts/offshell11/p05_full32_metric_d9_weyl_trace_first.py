#!/usr/bin/env python3
"""Project the sealed final Weyl covector along actual curvature and gamma trace duals."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_weyl_normalizer_fold import (
    A,DOC,P,Q,J,N,RAW101,CONTROL,Fold,WeylFrame,Relations,Budget,context,sha,packseed,ERRORS,LIVE,
)
from p05_full32_metric_d9_constraint_dual import RowSpace

PRIOR='e5dee8afe8a555afa05ab9831d03dc5b06bce545aafc9d01c63488ecbfb039a9'
FOLDED='1de19e1077fbe9423b3e9eec8ad0a1c1a043e47f2777e47c01753b2a636ebe35'
CURVATURE_CHECKPOINT='a5fe8f9e7d6585ed8227671d9328622f4597b214074141d09f0e00791febe458'
I3=pow(3,-1,P)
I9=pow(9,-1,P)
I90=pow(90,-1,P)


def push(a,b,c):
    Q.B.push(a,b,int(c))


def mapply(M,p,cc,tag):
    z={}
    for j,c in p.items():
        cc.meter(tag,len(M[j]))
        for k,v in M[j].items():push(z,k,c*v)
    return z


class Curvature:
    def __init__(self,f,T,cc,verified=None):
        self.f=f;self.cc=cc;self.rows=f.curv_constraints
        self.tr=defaultdict(dict)
        for j,t in enumerate(self.rows):
            for k,v in t.items():self.tr[k][j]=v
        assert Counter(q[0] for q in self.tr)=={6:330,7:121}
        if verified is None:
            rs=RowSpace(list(self.tr.values()))
            cc.meter('curvature_constraint_rank',rs.work)
            assert len(rs.piv)==396
        else:
            assert verified['rank_trace']==396 and verified['checked_transported_duals']==451
        cov=[]
        for j in range(1540):
            u,c=T.br((0,0,0,0,j))
            assert T.br(u)==((0,0,0,0,j),c)
            cov.append((u[4],pow(c,-1,P)))
        assert len({j for j,v in cov})==1540
        self.g=f.geo['gv'].copy()
        self.G=Q.T.inverse(self.g)
        pairs=list(combinations(range(11),2))
        self.i,self.j,self.k,self.l=np.array([[*pairs[u],*pairs[v]] for u,v in f.geo['V2']]).T
        self.scale=np.array([1 if a==b else 2 for a,b in f.geo['V2']],dtype=np.int64)
        i,j,k,l=self.i,self.j,self.k,self.l
        g=self.G
        self.gg=g[i,k]*g[j,l]-g[i,l]*g[j,k]
        if verified is None:
            for tag,v in self.tr.items():
                col={}
                for j,c in v.items():
                    i,x=cov[j];push(col,i,c*x)
                assert col and not self.project(col),('transported curvature trace column',tag)
        self.proof=verified or dict(shape=[451,1540],rank_trace=396,weyl_dimension=1144,checked_transported_duals=451,
                        checked_bianchi=330,checked_ricci=121,unit_denominators=[2,3,9,90],
                        native_B_inverse_monomial=True,projector_formula='remove Alt/3 and metric Ricci trace',
                        image_kernel_by_rank_identity=True)
    def trace(self,p):
        return mapply(self.rows,p,self.cc,'curvature_literal_trace')
    def project(self,p):
        v=p.copy()
        for tag,c in self.trace(p).items():
            if tag[0]!=6:continue
            b=self.tr[tag]
            self.cc.meter('curvature_bianchi_removal',len(b))
            for j,n in b.items():push(v,j,-c*n*I3)
        z=self.trace(v)
        if z:
            assert all(k[0]==7 for k in z)
            h=np.zeros((11,11),dtype=np.int64)
            for (_,i,j),c in z.items():h[i,j]=c
            assert np.array_equal(h,h.T)
            i,j,k,l=self.i,self.j,self.k,self.l
            g=self.G
            self.cc.meter('curvature_ricci_embedding_terms',6*1540+121)
            r=g[i,k]*h[j,l]-g[i,l]*h[j,k]-g[j,k]*h[i,l]+g[j,l]*h[i,k]
            s=int(np.sum(h*self.g)%P)
            u=self.scale*(-r*I9+self.gg*s*I90)%P
            for j in np.flatnonzero(u):push(v,int(j),u[j])
        assert not self.trace(v)
        return v
    def finite(self,F,g,p):
        q={}
        for j,c in p.items():
            a,b=self.f.geo['V2'][j]
            x,z=F.V2[g][a];y,t=F.V2[g][b]
            k=self.f.geo['w2n'][tuple(sorted((x,y)))]
            self.cc.meter('curvature_finite_action',2)
            push(q,k,c*z*t)
        return q


class Gamma:
    def __init__(self,f,T,cc):
        self.f=f;self.cc=cc
        self.keys=list(combinations_with_replacement(range(32),3))
        assert len(self.keys)==5984
        key=self.key={u:j for j,u in enumerate(self.keys)}
        trace=[];bi=[]
        for k in self.keys:
            v={}
            for g,c in T.trace((*k,0,0)).items():
                if g[0]==5:push(v,g[1]*32+g[2],c)
            trace.append(v)
            q,x=T.br((*k,0,0))
            assert T.br(q)==((*k,0,0),x)
            bi.append((key[q[:3]],pow(x,-1,P)))
        self.trace=trace
        ts=[{} for _ in range(352)]
        for j,t in enumerate(trace):
            b,x=bi[j]
            for k,c in t.items():push(ts[k],b,c*x)
        self.ts=ts
        gram=np.zeros((352,352),dtype=np.int64)
        for j,col in enumerate(ts):
            for k,v in mapply(trace,col,cc,'gamma_dual_gram_terms').items():gram[k,j]=v
        assert np.array_equal(gram,gram.T)
        self.blocks=[]
        left=set(range(352));det=[]
        while left:
            a=min(left);left.remove(a);stack=[a]
            for r in stack:
                for s in np.flatnonzero(gram[r]):
                    s=int(s)
                    if s in left:left.remove(s);stack.append(s)
            c=sorted(stack)
            assert len(c)==11
            m=gram[np.ix_(c,c)]
            cc.meter('gamma_gram_inverse_budget',len(c)**3)
            g=Q.T.inverse(m)
            assert np.array_equal(m@g%P,np.eye(len(c),dtype=np.int64))
            d=J.determinant(m,P)
            assert d
            det.append(d)
            self.blocks.append((c,g))
        assert len(self.blocks)==32
        for col in ts:
            assert col and not self.project(col)
        self.proof=dict(trace_shape=[352,5984],trace_rank=352,kernel_dimension=5632,
                        native_B_inverse_monomial=True,gram_blocks=[len(c) for c,_ in self.blocks],
                        gram_unit_determinants=det,projector_formula='I-B^{-1}T^t (TB^{-1}T^t)^{-1} T',
                        transported_duals_checked=352,full_gram_inverse_checked=True)
    def project(self,p):
        y=mapply(self.trace,p,self.cc,'gamma_literal_trace')
        if not y:return p.copy()
        v=p.copy()
        r=np.zeros(352,dtype=np.int64)
        for i,c in y.items():r[i]=c
        for k,g in self.blocks:
            x=r[k]
            if not x.any():continue
            self.cc.meter('gamma_gram_block_solve',len(k)**2)
            u=g@x%P
            for i,c in zip(k,u,strict=True):
                if not c:continue
                self.cc.meter('gamma_transpose_subtraction',len(self.ts[i]))
                for j,z in self.ts[i].items():push(v,j,-c*z)
        assert not mapply(self.trace,v,self.cc,'gamma_literal_trace')
        return v
    def finite(self,F,g,p):
        v={}
        for j,c in p.items():
            x,a=F.right(g,(*self.keys[j],0,0))
            # Use the literal spin degree-three action only, not the
            # spectator or curvature factor in the full tensor action.
            b=1
            s=F.s[g]
            for i in self.keys[j]:b=b*s[i][1]%P
            push(v,self.key[x[:3]],c*b)
        return v
    def root(self,r,p):
        v={}
        for j,c in p.items():
            z=self.keys[j]
            for i,k in enumerate(z):
                a=self.f.spin_terms[r][k]
                for w,d in a:
                    b=tuple(sorted((*z[:i],w,*z[i+1:])))
                    push(v,self.key[b],c*d)
                self.cc.meter('gamma_root_action',len(a))
        return v


def normalize(p):
    lead=p[min(p)]
    return lead,tuple(sorted((j,c*pow(lead,-1,P)%P) for j,c in p.items()))


def grouped(vec,mode,keys=None,cc=None):
    rows=defaultdict(dict)
    for (m,k),v in vec.items():
        if mode=='curv':
            rows[m,k[:4]][k[4]]=v
        else:
            rows[m,k[3],k[4]][keys[k[:3]]]=v
        if cc:cc.meter(mode+'_slice_gather',1)
    return rows


def apply_profiles(S,mode,rows,F,T):
    """Apply one idempotent to each normalized profile with a local cache."""
    copies={}
    idx=0
    ver=0
    out={}
    shapes=Counter()
    for key,p in rows.items():
        d,n=normalize(p)
        if mode=='gamma':
            # The weight is fixed across a slice of the tensor.
            w={sum(Q.WW[j] for j in S.keys[t]) for t,_ in n}
            assert len(w)==1
            k=(next(iter(w)),n)
        else:k=n
        if k not in copies:
            p0=dict(n)
            v=S.project(p0)
            assert S.project(v)==v
            for lab,_,_ in F.gens:
                g=F.edges[0,lab]
                a=S.finite(F,g,p0)
                b=S.finite(F,g,v)
                assert S.project(a)==b
                ver+=1
            for r in T.roots:
                a=S.root(r,p0) if mode=='gamma' else mapply(S.f.vec_terms[r],p0,S.cc,'curvature_root_action')
                b=S.root(r,v) if mode=='gamma' else mapply(S.f.vec_terms[r],v,S.cc,'curvature_root_action')
                assert S.project(a)==b
                ver+=1
            copies[k]=v
        v=copies[k]
        idx+=int(dict(n)!=v)
        shapes[len(v)]+=1
        for j,c in v.items():
            if mode=='curv':
                m,u=key
                k=(m,(*u,j))
            else:
                m,u,b=key
                k=(m,(*S.keys[j],u,b))
            push(out,k,d*c)
            S.cc.meter(mode+'_slice_scatter',1)
            if len(out)>LIVE:raise RuntimeError(('trace projector support cap',mode,len(out)))
    return out,dict(input_slices=len(rows),normalized_profiles=len(copies),changed_slices=idx,
                    projected_support=len(out),projected_slice_support_histogram=shapes,
                    checked_projector_equivariance=ver)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('prior',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--resume',type=Path)
    a=p.parse_args()
    assert sha(a.prior)==PRIOR and not a.out.exists()
    f0=a.prior.with_name(a.prior.stem+'-folded.json.gz')
    assert sha(f0)==FOLDED
    r=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(r)==RAW101
    t=monotonic()
    if a.resume:
        assert sha(a.resume)==CURVATURE_CHECKPOINT
        prev=A.load(a.resume)
        assert prev['payload']==FOLDED and prev['curvature_stage']['same_refolded_vector']
        assert prev['curvature_stage']['checked_projector_equivariance']==187
        assert prev['blocker']['stage']=='gamma profiles and signed refold'
    else:
        prev=None
    cc=Budget(prev['counted_moves'] if prev else 0)
    d=dict(schema='p05-d9-trace-first-folded-weyl-v1',prior_fold=PRIOR,payload=FOLDED,prime=P,cap=Q.CAP,
           preserved_101=RAW101,preserved_selected_crosses=400,no_root_closure=True,no_physical_contraction=True)
    if prev:
        d.update(reused_curvature_checkpoint=CURVATURE_CHECKPOINT,
                 retained_prior_charge=prev['counted_moves'],curvature_fold_not_replayed=True)
    def save():
        d.update(seconds=monotonic()-t,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                 counted_moves=cc.used,meter=cc.note())
        p=a.out.with_suffix('.tmp')
        p.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
        p.replace(a.out)
    stage='curvature Bianchi/Ricci projector'
    try:
        f=WeylFrame();T=Relations(f);F=Fold(f,cc)
        C=Curvature(f,T,cc,prev['curvature_projector'] if prev else None)
        d['curvature_projector']=C.proof
        stage='curvature profiles and signed refold'
        obj=json.loads(gzip.decompress(f0.read_bytes()))
        Z={(m,tuple(k)):v for (m,k),v in obj['folded']}
        del obj
        assert len(Z)==88156
        if prev:
            W=Z
            d['curvature_stage']=prev['curvature_stage']
        else:
            x,cert=apply_profiles(C,'curv',grouped(Z,'curv',cc=cc),F,T)
            assert cert['normalized_profiles']==11 and cert['input_slices']==3092
            old=cc.used
            W,drop=F.apply(x)
            d['curvature_stage']=dict(**cert,refolded_support=len(W),negative_input_terms=drop,
                                     same_refolded_vector=Z==W,refold_moves=cc.used-old)
        save()
        stage='independent cubic gamma projector and native unit Gram'
        G=Gamma(f,T,cc)
        d['gamma_projector']=G.proof
        stage='gamma profiles and signed refold'
        v,cert=apply_profiles(G,'gamma',grouped(W,'gamma',G.key,cc),F,T)
        old=cc.used
        V,dd=(W,0) if v==W else F.apply(v)
        d['gamma_stage']=dict(**cert,negative_input_terms=dd,refolded_support=len(V),
                             same_refolded_vector=V==W,same_before_refold=v==W,refold_moves=cc.used-old,
                             identity_skips_duplicate_refold=v==W)
        save()
        stage='archived nonzero Weyl row-100 control'
        car=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
        words,_,_,_,_,_,_,_,_,_,_,_,_,_,_=context(car,100)
        a0=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
        assert sha(a0)==CONTROL
        z=next(t for t in A.load(a0)['groups'] if t['highest']=='42200')
        p0=next(t for t in z['entries'] if t['row']==100)
        assert p0['values']==[33165] and p0['literal_branch']['compared_nonzero'] and z['native_norms']==[32948]
        q=packseed(f,N.E.packets(f,[words[100]]),[1])
        b0,bc=apply_profiles(C,'curv',grouped(q,'curv',cc=cc),F,T)
        c0,gc=apply_profiles(G,'gamma',grouped(b0,'gamma',G.key,cc),F,T)
        assert b0==c0==q
        h,drop=F.apply(c0)
        assert len(q)==1920 and len(h)==620 and not drop
        d['control']=dict(id=z['ids'][0],archived_nonzero_value=33165,raw_support=1920,folded_support=620,
                          fixed_before_fold_by_both_projectors=True,native_norm=32948,
                          signed_dots=p0['literal_dot_table'],physical_replay=False)
        d['after_both_traces']=dict(refolded_exact_support=len(V),matches_original_fold=(V==Z),
                                   genuine_invariant_witness=False)
        fo=a.out.with_name(a.out.stem+'-post-traces.json.gz')
        fo.write_bytes(gzip.compress((json.dumps(sorted(V.items()),separators=(',',':'))+'\n').encode(),mtime=0))
        d['after_both_traces']['payload']=sha(fo)
        save()
    except ERRORS as e:
        d['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
