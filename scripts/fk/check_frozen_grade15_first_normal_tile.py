#!/usr/bin/env python3
"""Evaluate the literal grade-19 to grade-15 normal tile in doubled type 1200."""

import argparse
from collections import Counter, defaultdict
from ctypes import CDLL, c_int, c_uint32, c_void_p
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum, axpy
from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock
from check_frozen_null_socle_source_preimage import PLAN_SHA, canonical, ds, get_chart, templates
from evaluate_frozen_null_next_frame_potentials import action
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_g27_cartan_augment import H1_coords, independent
from stage_frozen_literal_highest import LiteralPackets, SourceSampler, literal_rows, low_source_coordinates
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word


W = (12, 0, 0, 0)
LOW16 = 65535


def matter_banks(cl, wire, boost):
    """A0 and A1 before evaluation on the regular normal Clifford carrier."""
    by=[[] for _ in range(11)]
    for j,(_,labels) in enumerate(get_chart(cl,boost)):
        for v,s,z in labels:
            by[v].append((s,j,z))
    gamma, ci=cl['gamma_columns'],cl['C_inverse_columns']

    @lru_cache(None)
    def G(mask,s):
        k,c=ci[s]
        d,z=gamma_word(gamma,tuple(a for a in range(11) if mask>>a&1),k)
        return d,-c*z*(-1 if mask&1 else 1)

    out=[defaultdict(dict),defaultdict(dict)]
    for m,kind,k,l,v,axis,c in struct.iter_unpack('<7i',wire[12:]):
        if kind==2 or (kind==1 and axis not in (0,1)):
            continue
        for s,j,z in by[v]:
            f,cf=G(l,s)
            if kind==1:
                for n,sgn in enumerate((1,1 if axis==0 else -1)):
                    accum(out[n][m],(j,1<<f),sgn*z*c*cf)
            else:
                assert kind==0
                for e in range(32):
                    d,cd=G(k,e)
                    seq=(d,e,f)
                    word,sgn=canonical(seq)
                    diff=sum(x>=16 for x in seq)-(word>>16).bit_count()
                    assert diff in (0,2)
                    accum(out[diff//2][m],(j,word),2*z*c*cf*cd*sgn)
    return [{m:t for m,t in bank.items() if t} for bank in out]


def matter_variation(cl,wire,boost):
    """Compile just the central first-order term without traversing cubic survivors."""
    by=[[] for _ in range(11)]
    for j,(_,labels) in enumerate(get_chart(cl,boost)):
        for v,s,z in labels:
            by[v].append((s,j,z))
    gamma,ci=cl['gamma_columns'],cl['C_inverse_columns']
    @lru_cache(None)
    def G(mask):
        ds0=tuple(a for a in range(11) if mask>>a&1)
        calc=[gamma_word(gamma,ds0,k) for k,_ in ci]
        tab=tuple((d,-c*z*(-1 if mask&1 else 1)) for (d,z),(_,c) in zip(calc,ci,strict=True))
        inverse={d:e for e,(d,_) in enumerate(tab)}
        assert len(inverse)==32
        return tab,inverse,tuple(e for e,(d,_) in enumerate(tab) if e==d and e>=16)
    out=defaultdict(dict)
    for m,kind,k,l,v,axis,c in struct.iter_unpack('<7i',wire[12:]):
        if kind==2 or (kind==1 and axis not in (0,1)):continue
        L,_,_=G(l)
        if kind==0:K,inv,diag=G(k)
        for s,j,z in by[v]:
            f,cf=L[s]
            if kind==1:
                accum(out[m],(j,1<<f),(1 if axis==0 else -1)*z*c*cf)
                continue
            choices=set(diag)
            if f>=16:choices.update((f,inv[f]))
            for e in choices:
                d,cd=K[e]
                w,sgn=canonical((d,e,f))
                assert sum(q>=16 for q in (d,e,f))-(w>>16).bit_count()==2
                accum(out[m],(j,w),2*z*c*cf*cd*sgn)
    return {m:x for m,x in out.items() if x}


def quotient_variation(A,h,labels,p):
    # Same fixed boost basis for A in both orders. The metric is quotiented
    # on the moving annihilator of the literal covector p=(1+t,1-t).
    rows={(0,k):v for k,v in A.items() if k&3 in (0,3)}
    for a,b in combinations(range(2,11),2):
        m=(1<<a)|(1<<b)
        u,v=A.get(m|2,{}),A.get(m|1,{})
        rows[1,m]={x:c*pow(2,-1,p)%p for x,c in axpy(dict(u),v).items()}
        rows[3,m]=axpy(dict(u),v,-1)
    M={tuple(z):v for z,v in zip(labels,(h.get(j,{}) for j in range(len(labels))),strict=True)}
    for j in range(2,11):
        d=axpy(dict(M[0,j]),M[1,j])
        rows[4,j]={k:-v for k,v in d.items()}
    rows[5,0]=axpy({k:-2*v for k,v in M[0,0].items()},M[1,1],2)
    return {k:v for k,v in rows.items() if v}


def flatten(ops):
    by=defaultdict(list)
    for (k,g),terms in ops.items():
        for (j,w),z in terms.items():
            by[j].append((k,g,w,z))
    return by


@lru_cache(maxsize=262144)
def radical_step(word,hole):
    m=LOW16^hole
    power=(word&m).bit_count()
    parity=(hole&0xaaaa).bit_count()
    pending=word
    while pending:
        a=pending&-pending
        pending^=a
        parity+=(m&(a-1)).bit_count()
        m^=a
    return LOW16^m,power,(-1)**parity


def evaluate(x,ops,proj,p,imag,dq):
    h,rm,f=x
    raw=defaultdict(int)
    for j,c in h.items():
        for k,g,w,z in ops.get(j,()):
            dest,re,im=action(ds(w&LOW16))
            y=int(dest[f]);v=(int(re[f])+imag*int(im[f]))*z*c
            q=w>>16
            if q.bit_count()*y.bit_count()%2:v=-v
            for hole,coef in rm.items():
                m,power,e=radical_step(q,hole)
                if dq==4 or power==dq:
                    raw[k,g,m,y]+=e*coef*v
    out=defaultdict(int)
    for q,v in raw.items():
        if v%p:
            for j,z in proj.get(q,()):
                out[j]+=v*z
    return {j:v%p for j,v in out.items() if v%p}


def native_matrix(X,ops,audit,m,p,I,dq,lib):
    geo={k:j for j,k in enumerate(sorted({(k,g) for k,g,_,_ in audit}))}
    entries=sorted(((geo[k,g]<<24)|(h<<8)|f,z) for (k,g,h,f),z in audit.items())
    keys=[]; offs=[0]; proj=[]
    for k,lst in entries:
        keys.append(k)
        proj.extend((j,int(a)%p) for j,a in lst)
        offs.append(len(proj))
    active=sorted({w&LOW16 for a in ops.values() for _,_,w,_ in a})
    at={w:j for j,w in enumerate(active)}
    all_act=[action(ds(w)) for w in active]
    nx=np.array([d for d,_,_ in all_act],dtype=np.uint8)
    ph=np.array([(a+I*b)%p for _,a,b in all_act],dtype=np.uint16)
    term=[];bo=[0]
    for j in range(144):
        term.extend((geo[k,g],w>>16,at[w&LOW16],int(v)%p)
                    for k,g,w,v in ops.get(j,()) if (k,g) in geo and v%p)
        bo.append(len(term))
    ip=[];io=[0];f=[]
    for h,rm,f0 in X:
        ip.extend((j,mask,int(c*z)%p) for j,c in h.items() for mask,z in rm.items() if c*z%p)
        io.append(len(ip));f.append(f0)
    R=np.zeros((len(X),m),dtype=np.uint16)
    args=(np.asarray(io,dtype=np.uint32),np.asarray(ip,dtype=np.uint32),np.asarray(f,dtype=np.uint8),
          np.asarray(bo,dtype=np.uint32),np.asarray(term,dtype=np.uint32),
          np.asarray(keys,dtype=np.uint32),np.asarray(offs,dtype=np.uint32),np.asarray(proj,dtype=np.uint32),nx,ph,R)
    fn=lib.fk_normal_cartan_scatter
    fn.argtypes=[c_uint32]*5+[c_void_p]*len(args)
    fn.restype=c_int
    rc=fn(p,len(X),m,len(keys),dq,*(a.ctypes.data for a in args))
    assert rc==0,rc
    return R.T.astype(np.int64)


def matrix(X,bank0,bank1,audit,m,p,I,normal=False,lib=None):
    R=np.zeros((m,len(X)),dtype=np.int64)
    f0=flatten(bank0)
    f1=flatten(bank1) if bank1 else {}
    if lib:
        R=native_matrix(X,f0,audit,m,p,I,int(normal),lib)
        if normal:
            R+=native_matrix(X,f1,audit,m,p,I,0,lib)
        R%=p
        controls=sorted({0,len(X)//2,len(X)-1})
    else:
        controls=range(len(X))
    for j in controls:
        x=X[j]
        c=np.zeros(m,dtype=np.int64)
        for row,z in evaluate(x,f0,audit,p,I,int(normal)).items():c[row]=z
        if normal:
            for row,z in evaluate(x,f1,audit,p,I,0).items():c[row]+=z
        if lib:assert np.array_equal(R[:,j],c%p)
        else:R[:,j]=c
    return R%p


def rank(A,p):
    return len(rref(np.asarray(A,dtype=np.int64),p)[1])


def stage(root,archive,out,p,native=None,reuse_null=False):
    I=next(i for i in range(1,p) if i*i%p==p-1)
    lib=CDLL(str(native)) if native else None
    b=root/'physical-fk-pure-primitive-source-20261119'
    pp={'clifford':b/'null-clifford-section-complete-fixture.json',
        'metric':b/'null-metric-clifford-fixture.json',
        'plan':b/'strict-A3-formal-plan.bin'}
    assert sha(pp['plan'])==PLAN_SHA
    cl,m=(json.loads(pp[k].read_text()) for k in ('clifford','metric'))
    wire=pp['plan'].read_bytes()
    gamma=np.zeros((11,32,32),dtype=np.int64)
    C=np.zeros((32,32),dtype=np.int64)
    for a,R in enumerate(cl['gamma_columns']):
        for j,(k,z) in enumerate(R):gamma[a,k,j]=z
    for j,(k,z) in enumerate(cl['C_inverse_columns']):C[k,j]=-z
    assert np.array_equal(C@(gamma[0]+gamma[1]),2*np.diag([1]*16+[0]*16))
    assert np.array_equal(C@(gamma[0]-gamma[1]),2*np.diag([0]*16+[1]*16))
    fock=actual_fock(cl)
    H,R=(eigenspaces(cl,a,p,I) for a in (0,16))
    fields=(R,low_source_coordinates(cl,p,I),H1_coords(cl,H,p,I),H)
    Q={g:LiteralPackets(cl,p,I,(25-g)//2) for g in (15,19)}
    for g in Q:
        q=Q[g]
        geo=sorted({(k,x) for k,V,_ in q.packets for d in V.d for x in d})
        _,q.audit=q.projection(W,geo,True)
    raw={}
    widths={}
    ntests=0
    if p==257:
        g15=json.loads((archive/'gap-stage.json').read_text())
        report,=[q for q in g15['blocks'] if tuple(q['doubled_highest_weight'])==W]
        fn=archive/'gap'/'w-12_0_0_0'/'input.bin'
        assert sha(fn)==report['input_sha256']
        archived=np.fromfile(fn,dtype='<u2').reshape(report['raw_target_with_redundant_U'],report['sampled_source_count'])
    else:
        assert not reuse_null
    for grade in (15,19):
        if grade==15 and reuse_null:
            raw[15]=archived
            widths[15]=report['sampled_columns_by_boost']
            continue
        shift=(25-grade)//2
        m0=len(Q[grade].coords(W));m1=len(Q[15].coords(W))
        A0=[];A1=[];counts=[]
        for j,boost,F in zip(range(2+shift,6+shift),(-3,-1,1,3),fields,strict=True):
            S0=SourceSampler(fock,F,R,p,j)
            # Count only this weight. Expanding the two full character
            # products was larger than assembling the actual small block.
            Hmult=Counter(w for w,_ in F)
            Rmult=Counter(w for _,w in S0.combos)
            n=sum(c*d*len(S0.fibres.get(tuple(x-y-z for x,y,z in zip(W,r,h,strict=True)),()))
                  for r,c in Rmult.items() for h,d in Hmult.items())
            counts.append(n)
            if not n:continue
            X=S0.sample(W,list(range(n)),n)
            _,h,_,a=templates(cl,m,wire,boost,active_only=False)
            if grade==19:
                v=matter_variation(cl,wire,boost)
                if boost==-3:
                    u,v0=matter_banks(cl,wire,boost)
                    assert u==a and v0==v
            D=literal_rows(a,h,m['h_component_labels'],p,j,shift)
            Z=matrix(X,D,None,Q[grade].audit,m0,p,I,lib=lib)
            for j0 in (0,n//2,n-1):
                _,expected=independent(X[j0],D,Q[grade].audit,p,I)
                assert {i:int(Z[i,j0]) for i in np.flatnonzero(Z[:,j0])}==expected
                ntests+=1
            A0.append(Z)
            if grade==19:
                N=quotient_variation(v,h,m['h_component_labels'],p)
                A1.append(matrix(X,D,N,Q[15].audit,m1,p,I,normal=True,lib=lib))
            print('literal block',p,grade,boost,n,m0,flush=True)
        raw[grade]=np.concatenate(A0,axis=1)
        widths[grade]=counts
        if grade==19:normal=np.concatenate(A1,axis=1)
    if p==257 and not reuse_null:
        rng=np.random.default_rng(347952)
        indices=[];start=0
        for n,c in zip(widths[15],report['sampled_columns_by_boost'],strict=True):
            if c:indices.extend(start+int(i) for i in sorted(rng.choice(n,c,replace=False)))
            start+=n
        assert np.array_equal(raw[15][:,indices],archived), 'archived null raw input mismatch'
    m15,m19=map(lambda g:len(Q[g].coords(W)),(15,19))
    U={g:Q[g].project(W,raw[g]) for g in (15,19)}
    V=Q[15].project(W,normal)
    assert (rank(U[15],p),rank(U[19],p))==(11,4)
    joint=np.block([[U[19],np.zeros((m19,raw[15].shape[1]),dtype=np.int64)],[V,U[15]]])
    j=rank(joint,p)
    assert j in (15,16)
    out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/'blocks.npz',raw15=raw[15],raw19=raw[19],normal19to15=normal,
                        p15=U[15],p19=U[19],pnormal=V)
    j0=dict(prime=p,imaginary_unit=I,doubled_highest_weight=W,source_width_by_boost=widths,
            target_rows={15:m15,19:m19},independent_raw_null_checks=ntests,
            archived_raw_null_operators_replayed=p==257 and not reuse_null,
            archived_null_block_reused=reuse_null,
            archived_null_matrix_sha256=report['input_sha256'] if p==257 else None,
            rank_15=11,rank_19=4,joint_rank=j,
            finite_field_tile_rank=j-15,input_sha256={k:sha(f) for k,f in pp.items()},
            blocks_sha256=sha(out/'blocks.npz'),native_binary_sha256=sha(native) if native else None)
    (out/'receipt.json').write_text(json.dumps(j0,indent=2,sort_keys=True)+'\n')
    print(j0,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','archive','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--prime',type=int,default=257)
    p.add_argument('--native',type=Path)
    p.add_argument('--reuse-null',action='store_true')
    a=p.parse_args()
    stage(a.root,a.archive,a.out,a.prime,a.native,a.reuse_null)
