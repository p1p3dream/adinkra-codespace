#!/usr/bin/env python3
"""Replay actual grade-27 rows on small, true Spin(9) Cartan weight blocks."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

from check_frozen_flat_a3_injectivity import signed_comp
from check_frozen_g27_cartan_rank_dimensions import actual_fock,plus,nsum
from check_frozen_g29_high_head import ACT,bank
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart,templates
from solve_descendant_reduced_null_module import derivative
from verify_descendant_prolongation_certificate import sha


def eigenspaces(cl,start,p,i):
    g=cl['gamma_columns']
    S=cl['C_inverse_columns'][start:start+16]
    iv={t:(j,c) for j,(t,c) in enumerate(S)}
    J=[]
    for a in range(2,10,2):
        G=signed_comp(g[a],g[a+1])
        A=[]
        for b,(t,c) in enumerate(S):
            e,z=G[t]
            j,q=iv[e]
            assert j^b==1
            A.append((j,c*z*q))
        J.append(A)
    out=[]
    for a in range(0,16,2):
        b,q=J[0][a]
        assert b==a+1 and J[0][b]==(a,-q)
        for pm in (-1,1):
            z=(pm*i*J[0][b][1])%p
            ww=[]
            for D in J:
                j,c=D[b]
                assert j==a
                val=z*c%p
                assert val in (i,p-i) and val*z%p==D[a][1]%p
                ww.append(1 if val==i else -1)
            out.append((tuple(ww),{a:1,b:z}))
    assert len({x for x,q in out})==16
    return out


def add(A,k,v,p):
    u=(A.get(k,0)+v)%p
    if u:A[k]=u
    elif k in A:del A[k]


def wedge(v,c,p):
    ret={}
    for m,x in v.items():
        for j,z in c.items():
            if m>>j&1:continue
            add(ret,m|1<<j,x*z*(-1)**((m>>(j+1)).bit_count()),p)
    return ret


def input_cols(w,C,H,R,p):
    rcs=[]
    byf=defaultdict(list)
    for m,u in C.items():
        byf[u].append(m)
    for t in combinations(range(16),4):
        wt=nsum([R[j][0] for j in t])
        cont=[]
        for j,(hw,hx) in enumerate(H):
            total=plus(wt,hw)
            v=tuple(a-b for a,b in zip(w,total,strict=True))
            for m in byf.get(v,[]):
                cont.append((j,m))
        if not cont:continue
        rc={0:1}
        for j in t:rc=wedge(rc,R[j][1],p)
        assert rc
        for j,m in cont:
            rcs.append((H[j][1],rc,m))
    return rcs


def H3_index(A,cl):
    T,Y=bank(A,cl,include_b=True,add_b_to_rarita=False)
    all_sub=defaultdict(list)
    for i,rows in ((0,T),(1,Y)):
        for r,z in rows.items():
            for (h,word),coef in z.items():
                d=(word&ACT).bit_length()-1
                assert (i==0 and d==-1) or i==1 and 0<=d<16
                all_sub[h,word>>16].append((i,r,d,coef))
    return all_sub


def raw_expand(H,rad,f,idx,p,i):
    ret={}
    for h,x in H.items():
        for missing,y in rad.items():
            assert missing.bit_count()==4
            # Hodge dual covector complement into the ascending radical
            # coefficient word. The oriented missing set meets volume.
            s=(-1)**sum(a for a in range(16) if missing>>a&1)
            for a in range(16):
                b=1<<a
                if not missing&b:continue
                tri=missing^b
                # Descending three-radical action on ascending wedge.
                sign=s*(-1)**sum(k-int(a<k) for k in range(16) if tri>>k&1)
                for typ,r,d,coef in idx.get((h,tri),()):
                    if typ==0:
                        dest,c=f,1
                    else:
                        dest=f^(1<<(d//2))
                        src,(v,w)=derivative(d,dest)
                        assert src==f
                        c=v+i*w
                    add(ret,(typ,r,a,dest),sign*x*y*coef*c,p)
    return ret


def target_cartan_action(cl):
    G=cl['gamma_columns']
    S=cl['C_inverse_columns'][16:32]
    inv={t:(r,c) for r,(t,c) in enumerate(S)}
    out=[]
    for a in range(2,10,2):
        b=a+1
        Gamma=signed_comp(G[a],G[b])
        rad=[]
        for r,(t,c) in enumerate(S):
            z,x=Gamma[t]
            j,y=inv[z]
            # The raw missing label uses an ascending, not oriented,
            # complementary exterior basis.
            rad.append((j,c*x*y*(-1)**(r+j)))
        out.append((a,b,Gamma,rad))
    return out


def verify_target_weight(rows,w,act,fock,p,imag):
    for j,(a,b,G,rad) in enumerate(act):
        out={}
        for (kind,rep,r,m),value in rows.items():
            add(out,(kind,rep,r,m),value*imag*fock[m][j],p)
            new,sg=rad[r]
            add(out,(kind,rep,new,m),sg*value,p)
            if not kind:
                if bool(rep>>a&1)!=bool(rep>>b&1):
                    # Adjacent vector axes, so no intermediate wedge
                    # positions are crossed by this replacement.
                    change=rep^(1<<a)^(1<<b)
                    add(out,(kind,change,r,m),2*value*(1 if rep>>b&1 else -1),p)
            else:
                v,s=rep
                if v==a:
                    add(out,(kind,(b,s),r,m),-2*value,p)
                if v==b:
                    add(out,(kind,(a,s),r,m),2*value,p)
                t,coef=G[s]
                add(out,(kind,(v,t),r,m),coef*value,p)
        assert out=={k:x*imag*w[j]%p for k,x in rows.items() if x*imag*w[j]%p}, (w,j,len(rows))


def rank(inputs,index,p,imag,target,act,fock,weight):
    E={}
    touches=0
    original_rows=set()
    for h,rad,f in inputs:
        row=raw_expand(h,rad,f,index,p,imag)
        verify_target_weight(row,weight,act,fock,p,imag)
        touches+=len(row)
        original_rows.update(row)
        while row:
            piv=min(row)
            if piv in E:
                c=-row[piv]
                for k,x in E[piv].items():add(row,k,c*x,p)
            else:
                v=pow(row[piv],-1,p)
                E[piv]={k:v*z%p for k,z in row.items()}
                break
        if len(E)>=target:
            break
    return {"rank_lower_bound":len(E),"touched_native_rows":len(original_rows),
            "active_entry_work":touches}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for t in ('results','output'):
        ap.add_argument(t,type=Path)
    ap.add_argument('--blocks',type=int,default=12)
    a=ap.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    hf=a.results/'physical-dual-typed-first-local-gauge-20261119'
    pre=hf/'frozen-null-g27-Cartan-rank-preflight.json'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin',
           'Cartan_preflight':pre}
    cl,m=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    predata=json.loads(pre.read_bytes())
    chart=get_chart(cl,3)
    assert [(x[1][0][1]) for x in chart]==list(range(16))
    _,_,_,A=templates(cl,m,wire,3,active_only=False)
    idx=H3_index(A,cl)
    W=actual_fock(cl)
    act=target_cartan_action(cl)
    targets=sorted(predata['dominant_weight_counts'],key=lambda q:q['dense_elements'])[:a.blocks]
    proofs=[]
    for p in (65537,12289):
        imag=next(j for j in range(1,p) if j*j%p==p-1)
        H=eigenspaces(cl,0,p,imag)
        # The matrices are real orthogonal on the radical generator bank:
        # on the dual bank, -J^T=J in the raw basis. Use the same eigenvectors
        # to label the four omitted indices, then apply Hodge complement.
        R=eigenspaces(cl,16,p,imag)
        rr=[]
        for b in targets:
            w=tuple(b['doubled_weight'])
            X=input_cols(w,W,H,R,p)
            assert len(X)==b['source_columns']
            r=rank(X,idx,p,imag,b['target_rows'],act,W,w)
            assert r['rank_lower_bound']<=b['target_rows']
            rr.append({**b,**r})
            print(p,w,r['rank_lower_bound'],b['target_rows'],flush=True)
        proofs.append({'prime':p,'rows':rr})
    out={'schema':'11d-frozen-grade27-actual-Cartan-block-canary-v1',
         'inputs':{k:sha(v) for k,v in files.items()},
         'proofs':proofs,'literal_output_weight_checked':True,
         'scope':'Selected largest-weight canaries on raw output rows. No rank claim on other weights.'}
    a.output.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
