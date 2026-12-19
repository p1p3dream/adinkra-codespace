#!/usr/bin/env python3
"""Fold the saved Weyl dual by actual signed transverse normalizer relations."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_global_weyl_dual import (
    A,DOC,P,Q,J,N,L,RAW101,context,sha,WeylFrame,LiteralWeyl,Relations,ERRORS,
    weightE,weightR,Budget,raw_packets,fold,compress,LIVE,
)
from p05_full32_metric_b8_traceless_weyl import monomial,compose
from p05_full32_metric_b8_traceless_block import VK,ew,unpack

PILOT='d467be78cd23081b0281985ef07db8d971f79a58269830e2defa48aafe71b2e8'
SEED='11d48a4fb1443a9d75d8e6f31bbbd52cfa18ffd96ecf86f6ea82ae6c570fe792'
CONTROL='005614061c986fa21297d4914aab12cf2b60060dbd1d6e56da52ce698b0547e8'
ONE=lambda n:tuple((j,1) for j in range(n))


class Fold:
    def __init__(self,f,cc):
        w=LiteralWeyl(f)
        self.f=f; self.cc=cc
        Y=f.geo['Y'];Yi=Q.T.inverse(Y)
        gens=[]
        for lab,g in w.ops.items():
            raw=w.cert[lab]['raw_vector_images']
            A0=np.zeros((11,11),dtype=np.int64)
            for i,(j,c) in enumerate(raw):A0[j,i]=c
            v=monomial(Yi@A0@Y%P)
            gens.append((lab,g,v))
        self.gens=gens
        self.s=[];self.v=[];self.words=[]
        def add(a,b,word):
            k=tuple(j for j,c in b)
            reg[k]=len(self.s)
            self.s.append(a);self.v.append(b);self.words.append(word)
        reg={}
        add(ONE(32),ONE(11),[])
        self.torus=0
        idx={unpack(w):j for j,w in enumerate(Q.WW)}
        pairs=list(combinations(range(11),2))
        self.pi={k:i for i,k in enumerate(pairs)}
        all_minus=(-1,)*5
        self.edges={}
        for i,v in enumerate(self.v):
            # enumerate sees new reps appended by the BFS.
            for lab,a,b in self.gens:
                U=compose(a,self.s[i]); V=compose(b,v)
                key=tuple(j for j,c in V)
                if key in reg:
                    j=reg[key]
                    s=self.s[j];t=self.v[j]
                    assert [a for a,_ in U]==[a for a,_ in s]
                    ds=[int(b)*pow(int(c),-1,P)%P for (_,b),(_,c) in zip(U,s,strict=True)]
                    dv=[int(b)*pow(int(c),-1,P)%P for (_,b),(_,c) in zip(V,t,strict=True)]
                    d0=ds[idx[all_minus]]
                    ratios=[]
                    for k in range(5):
                        f0=tuple(1 if j==k else -1 for j in range(5))
                        ratios.append(ds[idx[f0]]*pow(d0,-1,P)%P)
                    for k,q in enumerate(Q.WW):
                        z=d0
                        for j,w0 in enumerate(unpack(q)):
                            if w0==1:z=z*ratios[j]%P
                        assert z==ds[k]
                    for i0,w0 in enumerate(VK):
                        z=1
                        for j,w1 in enumerate(w0):
                            if w1:z=z*pow(ratios[j],w1//2,P)%P
                        assert z==dv[i0]
                    z=1
                    for r in ratios:z=z*r%P
                    assert pow(z,2,P)==pow(d0,4,P)
                    self.torus+=1
                else:
                    add(U,V,[*self.words[i],lab]);j=len(self.s)-1
                self.edges[i,lab]=j
                cc.meter('normalizer_generator_edge',1)
        assert len(self.s)==384 and self.torus==384*7-383
        self.reg=reg
        self.perm=[tuple(k for k,_ in t) for t in self.v]
        self.inv=[]
        self.E=[];self.V2=[]
        for s,v,p in zip(self.s,self.v,self.perm,strict=True):
            po=[None]*len(p)
            for i,j in enumerate(p):po[j]=i
            self.inv.append(reg[tuple(po)])
            self.E.append([(j,pow(c,-1,P)) for j,c in s])
            row=[]
            for i,j in pairs:
                k,a=v[i];l,b=v[j]
                row.append((self.pi[tuple(sorted((k,l)))],a*b*(-1 if k>l else 1)%P))
            self.V2.append(row)
        self.masks={}
        self.stab={}
        self.rmemo={}
        self.negative=[]
        self.mask_orbit_count=0
        self.right_orbit_count=0
        self.negative_orbits=0
    def times(self,a,b):
        return self.reg[tuple(self.perm[a][j] for j in self.perm[b])]
    @lru_cache(maxsize=64000)
    def ext(self,g,m):
        s=1;u=0
        self.cc.meter('exterior_slot_visits',m.bit_count())
        for i in Q.T.subsets(m):
            j,c=self.E[g][i]
            s=s*c*Q.T.sign_insert(u,j)%P
            u|=1<<j
        return u,s
    def right(self,g,k):
        t=self.s[g]
        v=[t[i] for i in k[:4]]
        ij=self.f.geo['V2'][k[4]]
        u,a=self.V2[g][ij[0]]
        w,b=self.V2[g][ij[1]]
        s=a*b
        for _,z in v:s=s*z%P
        j=self.f.geo['w2n'][tuple(sorted((u,w)))]
        self.cc.meter('right_slot_visits',6)
        return (*sorted(x for x,_ in v[:3]),v[3][0],j),s
    def move(self,g,key):
        m,k=key
        u,s=self.ext(g,m);a,b=self.right(g,k)
        return (u,a),s*b%P
    def check_live(self):
        n=len(self.masks)+len(self.rmemo)+len(self.negative)
        if n>LIVE:raise RuntimeError(('signed canonicalization live cap',n))
    def mask_group(self,m):
        if m in self.masks:return self.masks[m]
        direct={}
        fixed=[]
        for g in range(len(self.s)):
            u,s=self.ext(g,m)
            direct.setdefault(u,g)
            if u==m:fixed.append(g)
        u=min(direct);g0=direct[u]
        assert len(direct)*len(fixed)==len(self.s)
        for m1,g in direct.items():
            turn=self.times(g0,self.inv[g])
            self.masks[m1]=(u,turn)
        self.stab[u]=[]
        for g in fixed:
            z=self.times(g0,self.times(g,self.inv[g0]))
            uu,s=self.ext(z,u)
            assert uu==u
            self.stab[u].append((z,s))
        self.mask_orbit_count+=1
        self.check_live()
        return self.masks[m]
    def right_orbit(self,m,k):
        if (m,k) in self.rmemo:return self.rmemo[m,k]
        self.right_orbit_count+=1
        distinct={}
        bad=None
        for g,s in self.stab[m]:
            a,b=self.right(g,k)
            c=s*b%P
            if a not in distinct:
                distinct[a]=(g,c)
            elif distinct[a][1]!=c and bad is None:
                # Produce an actual negative stabilizer, not a guessed sign.
                v,d=distinct[a]
                z=self.times(self.inv[v],g)
                u,w=self.move(z,(m,k))
                assert u==(m,k) and w==c*pow(d,-1,P)%P
                if w!=P-1:
                    assert w*w%P==P-1
                    z=self.times(z,z)
                    assert self.move(z,(m,k))==((m,k),P-1)
                bad=z
        if bad is not None:
            self.negative_orbits+=1
            self.negative.append((m,k,bad))
            for a in distinct:self.rmemo[m,a]=(None,0)
        else:
            a=min(distinct)
            c=distinct[a][1]
            for z,(_,d) in distinct.items():self.rmemo[m,z]=((m,a),c*pow(d,-1,P)%P)
        self.check_live()
        return self.rmemo[m,k]
    def canon(self,term):
        m,k=term
        m0,g=self.mask_group(m)
        x,c=self.move(g,term)
        assert x[0]==m0
        a,s=self.right_orbit(*x)
        return a,c*s%P
    def apply(self,vec):
        out={};dropped=0
        for k,v in vec.items():
            a,c=self.canon(k)
            if a is None:
                dropped+=1
            else:
                Q.B.push(out,a,c*v)
            self.cc.meter('fold_terms',1)
        return out,dropped
    def root_lifts(self,roots):
        use={}
        for g,V in enumerate(self.v):
            for r in roots:
                x=unpack(r)
                u=[0]*5
                for j,v in enumerate(x):
                    if v:
                        k=VK.index(tuple(2 if l==j else 0 for l in range(5)))
                        a,_=V[k]
                        for l,z in enumerate(VK[a]):u[l]+=z*v//2
                use.setdefault(ew(tuple(u)),(g,r))
        assert len(use)==48
        return use


def packseed(f,pack,weights):
    """One raw control, assembled from packets but never physically read."""
    seed=fold(raw_packets(f,pack,weights),weights,0)
    _,src=compress(seed,None,emit=True,nrows=1,work_cap=Q.CAP)
    q={}
    for w,a,e in src:
        for m,b in e[0]:
            for x,c in a:
                for j,z in f.polar.items():
                    Q.B.push(q,(m,(*x,j)),b*c*z)
    return q


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('previous',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert sha(x.previous)==PILOT and not x.out.exists()
    st=monotonic()
    p0=A.load(x.previous)
    seed=x.previous.with_name(x.previous.stem+'-seed.json.gz')
    assert sha(seed)==SEED and p0['literal_seed']['raw_seed_payload']==SEED
    r101=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(r101)==RAW101
    out=dict(schema='p05-d9-direct-weyl-s1-signed-normalizer-fold-v1',previous=PILOT,seed=SEED,
             preserved_101=RAW101,preserved_selected_crosses=400,prime=P,cap=Q.CAP,
             no_physical_contractions=True,no_old_incidence_expansion=True)
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   metered_slot_work=cc.used,meter=cc.note())
        p=x.out.with_suffix('.tmp')
        p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        p.replace(x.out)
    save()
    stage='actual signed normalizer and torus ambiguity'
    try:
        f=WeylFrame()
        F=Fold(f,cc)
        out['normalizer']=dict(order=len(F.s),generators=[j for j,_,_ in F.gens],
                              torus_collisions=F.torus,certified_weight_zero_character=True,
                              dual_exterior='inverse-transpose including exterior reordering',
                              curvature='symmetric square of signed exterior pair action',
                              representatives=F.words)
        stage='sealed raw nonzero row-100 control'
        c=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
        assert sha(c)==CONTROL
        r=next(t for t in A.load(c)['groups'] if t['highest']=='42200')
        v=next(t for t in r['entries'] if t['row']==100)
        assert r['native_norms']==[32948] and v['values']==[33165]
        assert v['literal_branch']['compared_nonzero']
        assert sha(c.with_name(c.stem+'-42200-row100-dots.json'))==v['literal_dot_table']
        car=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
        words,_,_,_,_,_,_,_,_,_,_,_,_,_,_=context(car,100)
        raw=packseed(f,N.E.packets(f,[words[100]]),[1])
        Z,sz=F.apply(raw)
        assert Z
        check=F.edges[0,'s2']
        moved={}
        for k,a in raw.items():
            b,c=F.move(check,k)
            Q.B.push(moved,b,a*c)
        ZZ,sz2=F.apply(moved)
        assert Z==ZZ
        out['sealed_control']=dict(id=r['ids'][0],raw_row100_value=33165,native_norm=32948,
                                   unfolded_terms=len(raw),folded=len(Z),negative_hits=sz,transformed_negative_hits=sz2,
                                   equality_after_independent_generator='s2',archive=CONTROL,
                                   signed_dots=v['literal_dot_table'],actual_invariant_value_unchanged_by_quotient=True)
        del moved,raw,Z,ZZ
        save()
        stage='saved S1 seed canonicalization'
        flat=json.loads(gzip.decompress(seed.read_bytes()))
        raw={(m,tuple(k)):v for (m,k),v in flat}
        del flat
        assert len(raw)==285240 and all(weightE(m)==weightR(f,k) for m,k in raw)
        base=cc.used
        Z,sz=F.apply(raw)
        charge=cc.used-base
        fo=x.out.with_name(x.out.stem+'-folded.json.gz')
        payload=dict(folded=sorted(Z.items()),negative_stabilizers=F.negative)
        fo.write_bytes(gzip.compress((json.dumps(payload,separators=(',',':'))+'\n').encode(),mtime=0))
        out['fold_result']=dict(input_terms=len(raw),input_masks=len({m for m,k in raw}),folded_terms=len(Z),
               folded_masks=len({m for m,k in Z}),negative_input_terms=sz,
               cached_mask_transversals=len(F.masks),cached_mask_stabilizers=len(F.stab),
               cached_right_images=len(F.rmemo),negative_orbit_records=len(F.negative),
               actual_seed_slot_work=charge,payload=sha(fo))
        save()
        if not Z:
            out['signed_normalizer_zero_verified']=True
            save()
            return
        stage='folded root and trace pricing only'
        del raw
        rel=Relations(f)
        lifts=F.root_lifts(rel.roots)
        picked=sorted(Z)[:24]
        stats=dict(sample_rows=len(picked),root_types_in_normalizer_orbits=len(lifts),
                   unique_origin_root_columns=0,unique_origin_trace_columns=0,pre_fold_column_terms=0,
                   post_fold_column_terms=0,nonzero_reduced_columns=0,one_step_unobserved_keys=0)
        outer=set();seen=set()
        for x0 in picked:
            m,k=x0
            for rr,(g,r) in lifts.items():
                u,_=F.move(F.inv[g],x0)
                for t,v in rel.prec_rel(u,r).items():
                    t0,_=F.move(g,t)
                    ck=(rr,t0)
                    if ck in seen:continue
                    seen.add(ck)
                    col=rel.eval_rel(t,r)
                    assert col.get(u,0)==v
                    col0={}
                    for q0,c in col.items():
                        j0,s=F.move(g,q0);Q.B.push(col0,j0,c*s)
                    stats['unique_origin_root_columns']+=1;stats['pre_fold_column_terms']+=len(col0)
                    zz,_=F.apply(col0)
                    stats['post_fold_column_terms']+=len(zz)
                    stats['nonzero_reduced_columns']+=bool(zz)
                    outer.update(zz.keys()-Z.keys())
            kk,c=rel.br(k)
            for tr,v in rel.trace(kk).items():
                z0=(m,tr)
                if z0 in seen:continue
                seen.add(z0)
                q0=rel.tcol(tr,weightE(m))
                assert q0[k]==v*pow(c,-1,P)%P
                col={(m,k):v for k,v in q0.items()}
                stats['unique_origin_trace_columns']+=1;stats['pre_fold_column_terms']+=len(col)
                zz,_=F.apply(col)
                stats['post_fold_column_terms']+=len(zz)
                stats['nonzero_reduced_columns']+=bool(zz)
                outer.update(zz.keys()-Z.keys())
        stats['one_step_unobserved_keys']=len(outer)
        stats['sample_only_no_closed_incidence']=True
        stats['full_feasibility_certified']=False
        out['root_trace_price']=stats
        out['global_zero_or_invariant_witness']=False
        save()
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
