#!/usr/bin/env python3
"""Stage literal joint metric/A3 Cartan blocks on the minimal timelike Clifford module."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_int,c_void_p
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
import json
from pathlib import Path
import struct
import time

import numpy as np

from check_frozen_flat_a3_injectivity import PIN,accum
from replay_frozen_full_null_physical_lift import PLAN_SHA
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha
from verify_frozen_timelike_metric_rank import plus

ZERO=(0,)*5
EXACT_REPLAY_PRIMES=(65521,65497,65449,65437,65413)


def neg(w):
    return tuple(-a for a in w)


def matrices(g):
    G=np.zeros((11,32,32),dtype=np.int64)
    for a in range(11):
        for s,(t,c) in enumerate(g[a]):
            G[a,t,s]=c
    return G


def spin_cartan(g,p,I):
    rot=[g[i]@g[i+1] for i in range(1,11,2)]
    spin={}
    eye=np.eye(32,dtype=np.int64)
    for w in product((-1,1),repeat=5):
        P=eye.copy()
        for i,a in enumerate(w):
            P=(P-I*a*rot[i]@P)%p
        j=int(np.flatnonzero(np.any(P,axis=0))[0])
        v=P[:,j]*pow(int(P[np.flatnonzero(P[:,j])[0],j]),-1,p)%p
        assert all(np.array_equal(r@v%p,I*a*v%p) for r,a in zip(rot,w,strict=True))
        spin[w]=v
    E=np.column_stack(list(spin.values()))
    order=[w for w in spin if np.prod(w)==1]
    S=[spin[w] for w in order]
    T=[spin[neg(w)]*pow(int(spin[w]@spin[neg(w)])%p,-1,p)%p for w in order]
    assert np.array_equal(np.asarray(S)@np.asarray(T).T%p,np.eye(16,dtype=np.int64))
    D=np.column_stack([*T,*(I*x%p for x in S)])
    J=np.block([[np.zeros((16,16),dtype=np.int64),np.eye(16,dtype=np.int64)],
                [np.eye(16,dtype=np.int64),np.zeros((16,16),dtype=np.int64)]])
    assert np.array_equal(D@J@D.T%p,I*eye)
    assert E.shape==(32,32)
    return spin,order,D


def vector_cartan(p,I):
    order=[]
    for j in range(5):
        for s in (-1,1):
            w=tuple(2*s*int(k==j) for k in range(5))
            v={2*j+1:1,2*j+2:(I*s)%p}
            d={2*j+1:pow(2,-1,p),2*j+2:(-I*s*pow(2,-1,p))%p}
            order.append((w,v,d))
    return [(ZERO,{0:1},{0:1}),*order]


def wedge_dual(ds):
    out={0:1}
    for D in ds:
        r={}
        for m,n in out.items():
            for a,s in D.items():
                if not m>>a&1:
                    accum(r,m|(1<<a),n*s*(-1)**((m>>(a+1)).bit_count()))
        out=r
    return out


def normalize(Aops,p):
    # O_i (i<16) creates, O_{i+16} contracts, and {O_i,O_{i+16}}=1.
    tr=sum(int(Aops[i+16,i]) for i in range(16))%p
    rows=[]
    for a,b in combinations(range(32),2):
        z=(int(Aops[a,b])-int(Aops[b,a]))%p
        if z:rows.append((a,b,z))
    return tr,rows


@lru_cache(None)
def elementary(j,m):
    n=j%16
    if ((m>>n)&1)==int(j>=16):
        return (m^(1<<n)),(-1)**((m&((1<<n)-1)).bit_count())
    return m,0


def compile_bank(lib,p,I,G,C,D,spin,creation,vec,by,psi,outM,outA,idsM,idsA,qplan,gamma_charge):
    t=time.monotonic()
    N=5489*220
    tags=np.empty(N,dtype='<u4')
    coeff=np.empty(N,dtype='<u2')
    ordered=[(q,j,w) for q,L in ((0,idsM),(1,idsA)) for j,w in sorted(L.items())]
    hw=np.asarray([w for _,_,w in ordered],dtype=np.int16)
    j0={(q,j):k for k,(q,j,_) in enumerate(ordered)}
    Q=sorted({b for r in by.values() for kind,b in r if kind==0}|{b for b,_ in psi.values()})
    qi={b:k for k,b in enumerate(Q)}
    qd=[];qs=[0]
    for b in Q:
        u,v=qplan(b)
        if u:qd.append((0,0,u))
        qd.extend((2,l+32*r,s) for l,r,s in v)
        qs.append(len(qd))
    qs=np.asarray(qs,dtype='<u4')
    qd=np.asarray(qd,dtype='<i4')
    by_range=defaultdict(list)
    Gtab={}
    for (a,l),terms in by.items():
        gg=len(Gtab)
        Gtab[a,l]=gg
        out={}
        for (k,b),r in terms.items():
            for m,x in r.items():
                for j,_,c in outA[m]:
                    accum(out,(gg,j0[1,j],qi[b] if k==0 else 0,k),x*c)
        by_range[a].extend((*k,v%p) for k,v in out.items() if v%p)
    lkeys=defaultdict(list)
    for (a,l),i in Gtab.items():lkeys[a].append((l,i))
    scalar={}
    for m,(b,x) in psi.items():
        for j,_,c in outA[m]:accum(scalar,(0,j0[1,j],qi[b],2),x*c)
    modes=np.asarray([*creation,*map(neg,creation)],dtype=np.int16)
    ctypes_compile=lib.fk_compile_timelike_bank
    ctypes_compile.argtypes=[c_int,c_int]+[c_void_p]*4+[c_int]+[c_void_p]*3+[c_int]
    ctypes_compile.restype=c_int
    alltag=[];allcoef=[];offsets=[0]
    # Preserve exactly the source component order in the direct stager.
    jobs=[(wv,v,ws,s) for wv,v,_ in vec[1:] for ws,s in spin.items()]+[(ZERO,None,ZERO,None)]
    for wv,v,ws,s in jobs:
        L=np.zeros((len(Gtab),32),dtype='<u2')
        M={}
        if v:
            F={a:c*s%p for a,c in v.items()}
            F[0]=(-G[0]@sum((G[a]@x for a,x in F.items()),np.zeros(32,dtype=np.int64)))%p
            Ha={a:C@x%p for a,x in F.items()}
            for a,h in Ha.items():
                for l,i in lkeys[a]:
                    L[i]=(gamma_charge(l)@h)@D%p
            records=[r for a in Ha for r in by_range[a]]
            for a,x in F.items():
                if not a:continue
                for b in range(1,11):
                    u=tuple(sorted((a,b)))
                    lx=(G[b]@x)@D%p
                    for j,_,coef in outM[u]:
                        g=j0[0,j];c=coef*(2 if a==b else 1)
                        for f,uf in enumerate(lx):
                            if uf:accum(M,(g,1,f),int(uf)*c)
        else:
            records=[(*k,v%p) for k,v in scalar.items() if v%p]
            for a in range(1,11):
                for j,_,coef in outM[a,a]:accum(M,(j0[0,j],0,0),32*I*coef)
        V=np.asarray(records,dtype='<i4')
        seed=np.asarray([(*k,v%p) for k,v in sorted(M.items()) if v%p],dtype='<i4')
        n=ctypes_compile(p,len(V),V.ctypes.data,L.ctypes.data,qs.ctypes.data,qd.ctypes.data,
                         len(seed),seed.ctypes.data,tags.ctypes.data,coeff.ctypes.data,N)
        assert n>=0
        a=tags[:n].copy();b=coeff[:n].copy()
        ar=(a>>15)&3
        delta=np.zeros((n,5),dtype=np.int16)
        for l in range(3):delta+=modes[(a>>(5*l))&31]*(ar>l)[:,None]
        assert np.all(delta+hw[a>>17]==np.asarray(plus(wv,ws),dtype=np.int16)),(len(offsets),n)
        alltag.append(a);allcoef.append(b);offsets.append(offsets[-1]+n)
    offsets=np.asarray(offsets,dtype='<u4');alltag=np.concatenate(alltag);allcoef=np.concatenate(allcoef)
    assert len(offsets)==322 and len(alltag)==len(allcoef)==offsets[-1]
    print('native compiled bank',len(alltag),'terms in',time.monotonic()-t,'seconds',flush=True)
    return offsets,alltag,allcoef


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','output'):
        a.add_argument(k,type=Path)
    a.add_argument('--weight',type=int,nargs=5,action='append',default=[])
    a.add_argument('--rank-plan',type=Path)
    a.add_argument('--prime',type=int,default=257)
    a.add_argument('--negative-i',action='store_true')
    a.add_argument('--native-library',type=Path)
    a.add_argument('--threads',type=int,default=4)
    a.add_argument('--bank-wire',type=Path)
    a.add_argument('--wire-only',action='store_true')
    z=a.parse_args()
    p=z.prime
    assert (not z.bank_wire or z.native_library) and (not z.wire_only or z.bank_wire)
    assert p in (257,509,*EXACT_REPLAY_PRIMES)
    wanted=z.weight
    if z.rank_plan:
        plan=json.loads(z.rank_plan.read_bytes())
        wanted=[*wanted,*plan['suggested_smaller_stage_weights']]
    else:
        plan=None
    assert wanted
    I=next(i for i in range(1,p) if i*i%p==p-1)
    if z.negative_i:I=p-I
    r=z.results/'physical-fk-pure-primitive-source-20261119'
    g=z.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    files={'clifford':r/'null-clifford-section-complete-fixture.json','metric':r/'null-metric-clifford-fixture.json',
           'timelike_bracket':g/'global-translation-20261119.json','plan':r/'strict-A3-formal-plan.bin'}
    assert sha(files['plan'])==PLAN_SHA and sha(files['timelike_bracket'])==PIN
    cl,metric,tl=(json.loads(files[k].read_bytes()) for k in ('clifford','metric','timelike_bracket'))
    G=matrices(cl['gamma_columns'])
    assert cl['gamma_columns']==tl['gamma_columns']
    assert all(tl['translation_i_coefficients'][s][t][0]==int(s==t) for s in range(32) for t in range(32))
    spin,creation,D=spin_cartan(G,p,I)
    vec=vector_cartan(p,I)
    W=[ZERO]*65536
    fock=defaultdict(list)
    for m in range(65536):
        if m:
            j=(m&-m).bit_length()-1
            W[m]=plus(W[m^(1<<j)],creation[j])
        fock[W[m]].append(m)

    Cinv=np.zeros((32,32),dtype=np.int64)
    for j,(s,c) in enumerate(cl['C_inverse_columns']):Cinv[s,j]=c
    C=Cinv.T
    assert np.array_equal(C@Cinv,np.eye(32,dtype=np.int64))
    @lru_cache(None)
    def gamma_charge(mask):
        M=-Cinv.copy()
        for i in range(10,-1,-1):
            if mask>>i&1:
                M=(-1 if i==0 else 1)*G[i]@M
        return M
    @lru_cache(None)
    def qplan(k):
        return normalize(((D.T@gamma_charge(k))%p@D)%p,p)
    @lru_cache(65536)
    def Q(k,m):
        c,A=qplan(k)
        out={m:c} if c else {}
        for a,b,x in A:
            y,s=elementary(b,m)
            if s:
                y,t=elementary(a,y)
                if t:accum(out,y,x*s*t)
        return {j:v%p for j,v in out.items() if v%p}
    def apply_linear(c,m):
        out={}
        for j,t in enumerate(c):
            if t:
                y,s=elementary(j,m)
                if s:accum(out,y,int(t)*s)
        return out

    wire=files['plan'].read_bytes()
    assert wire[:8]==b'FKSTRA31' and len(wire)==12+28*struct.unpack_from('<I',wire,8)[0]
    by=defaultdict(lambda:defaultdict(dict))
    psi={}
    for m,kind,k,l,v,axis,c in struct.iter_unpack('<7i',wire[12:]):
        if kind==2:
            # The binary plan uses the legacy scalar. The actual typed
            # metric scalar obeys Psi_legacy=(11 i/2) Psi_metric, as in
            # StrictTypedA3Plan::threeform. This stager uses twice A3.
            psi[m]=(k,11*I*c)
        elif kind==0 or axis==0:
            accum(by[v,l][kind,k],m,(2 if kind==0 else I)*c)
    by_axis=defaultdict(list)
    for (v,l),op in by.items():
        by_axis[v].append((l,op))
    sp_metric=list(combinations_with_replacement(range(1,11),2))
    outM=defaultdict(list)
    for a0,b0 in sp_metric:
        wa,_,da=vec[a0]; wb,_,db=vec[b0]
        w=plus(wa,wb)
        for a,c in da.items():
            for b,d in db.items():
                outM[tuple(sorted((a,b)))].append(((a0,b0),w,int(c*d%p)))
    outA=defaultdict(list)
    for ix in combinations(range(11),3):
        w=plus(plus(vec[ix[0]][0],vec[ix[1]][0]),vec[ix[2]][0])
        for m,c in wedge_dual([vec[a][2] for a in ix]).items():
            outA[m].append((ix,w,int(c%p)))
    assert len(outA)==len(psi)==165
    idsM={j:w for vv in outM.values() for j,w,_ in vv}
    idsA={j:w for vv in outA.values() for j,w,_ in vv}
    assert len(idsM)==55 and len(idsA)==165
    lib=None
    if z.native_library:
        lib=CDLL(str(z.native_library))
        offsets,btag,bcoef=compile_bank(lib,p,I,G,C,D,spin,creation,vec,by,psi,outM,outA,idsM,idsA,qplan,gamma_charge)
        native=lib.fk_stage_timelike_bank
        native.argtypes=[c_int]*4+[c_void_p]*8
        native.restype=c_int
        fidx=np.empty(65536,dtype='<u2')
        for v in fock.values():fidx[v]=np.arange(len(v),dtype='<u2')
        spin_indices={w:j for j,w in enumerate(spin)}
    z.stage.mkdir(parents=True,exist_ok=True)
    if z.bank_wire:z.bank_wire.mkdir(parents=True,exist_ok=True)
    results=[]
    check={} if plan is None else {tuple(x['doubled_weight']):x for x in plan['blocks']}
    for target in dict.fromkeys(map(tuple,wanted)):
        columns=[]
        for k,(wv,v,_) in enumerate(vec[1:],1):
            for ws,s in spin.items():
                base=plus(wv,ws)
                for f in fock[plus(target,neg(base))]:
                    columns.append((k,v,ws,s,f))
        columns.extend((0,{},{},None,f) for f in fock[target])
        rows=[(k,j,f) for k,L in ((0,idsM),(1,idsA)) for j,w in sorted(L.items())
              for f in fock[plus(target,neg(w))]]
        lookup={x:i for i,x in enumerate(rows)}
        shape=(len(rows),len(columns))
        M=None if lib else np.zeros(shape,dtype='<u2')
        print('staging',target,*shape,flush=True)
        bank_info={}
        if lib:
            cd=np.asarray([((32*(k-1)+spin_indices[ws] if k else 320)<<16)|f
                           for k,_,ws,_,f in columns],dtype='<u4')
            count=np.asarray([len(fock[plus(target,neg(w))]) for L in (idsM,idsA)
                              for _,w in sorted(L.items())],dtype='<u4')
            base=np.r_[np.uint32(0),np.cumsum(count[:-1],dtype=np.uint32)].astype('<u4')
            assert int(count.sum())==len(rows)
            if z.bank_wire:
                target_wire=z.bank_wire/('w-'+'_'.join(map(str,target))+'.bank')
                with target_wire.open('wb') as dst:
                    dst.write(b'FKTMCO01'+struct.pack('<5I',p,*shape,len(btag),220))
                    for arr in (offsets,btag,bcoef,cd,base,count,fidx):arr.tofile(dst)
                bank_info={'bank_wire':target_wire.name,'bank_sha256':sha(target_wire)}
            if not z.wire_only:
                A=np.empty(shape,dtype='<u2',order='F')
                assert native(p,*shape,z.threads,offsets.ctypes.data,btag.ctypes.data,bcoef.ctypes.data,
                              cd.ctypes.data,base.ctypes.data,count.ctypes.data,fidx.ctypes.data,A.ctypes.data)==0
                M=A
        for n,(k,v,ws,s,f) in enumerate(columns if lib is None else ()):
            rawM={};rawA={}
            if k:
                # H_0 is set by the Lorentz gamma trace, then convert to
                # the lower source spinor chart used by the certified A3 plan.
                FF={a:c*s%p for a,c in v.items()}
                FF[0]=(-G[0]@sum((G[a]@x for a,x in FF.items()),np.zeros(32,dtype=np.int64)))%p
                H={a:C@x%p for a,x in FF.items()}
                for a,x in FF.items():
                    if not a:continue
                    for b in range(1,11):
                        u=tuple(sorted((a,b)))
                        for y,c in apply_linear((G[b]@x)@D%p,f).items():
                            accum(rawM,(u,y),c*(2 if a==b else 1))
                for a,l,terms in ((a,l,q) for a in H for l,q in by_axis[a]):
                    X=apply_linear((gamma_charge(l)@H[a])@D%p,f)
                    if not X:continue
                    for (kind,t),outs in terms.items():
                        if kind==0:
                            QX={}
                            for x,c in X.items():
                                for y,b in Q(t,x).items():accum(QX,y,c*b)
                        else:
                            QX=X
                        for m,c in outs.items():
                            for y,b in QX.items():accum(rawA,(m,y),c*b)
            else:
                for j in range(1,11):rawM[(j,j),f]=32*I
                for m,(b,c) in psi.items():
                    for y,t in Q(b,f).items():accum(rawA,(m,y),c*t)
            for q,raw,table in ((0,rawM,outM),(1,rawA,outA)):
                projected={}
                for (m,f0),x in raw.items():
                    if x%p:
                        for j,w,c in table[m]:accum(projected,(j,f0),x%p*c)
                for (j,f0),x in projected.items():
                    if x%p:
                        assert (q,j,f0) in lookup,(target,n,q,j,f0, W[f0],(idsM,idsA)[q][j])
                        M[lookup[q,j,f0],n]=x%p
        met=sum(q==0 for q,_,_ in rows)
        if target in check:
            assert (len(rows),len(columns),met)==tuple(check[target][x] for x in ('rows','columns','metric_rows'))
        stage_fields={}
        if M is not None:
            f=z.stage/('w-'+'_'.join(map(str,target))+'.u16')
            M.tofile(f)
            stage_fields={'file':f.name,'sha256':sha(f),'nnz':int(np.count_nonzero(M))}
        results.append({'doubled_weight':target,'rows':shape[0],'columns':shape[1],
                        'metric_rows':met,'matter_rows':shape[0]-met,**stage_fields,**bank_info,
                        'all_nonzero_Cartan_outputs_resolved':True})
        publish(z.output,{'schema':'11d-frozen-timelike-literal-Cartan-stage-v2','prime':p,'imaginary_unit':I,
                          'scale_bank_uses_typed_metric_normalization':True,
                          'inputs':{k:sha(v) for k,v in files.items()},'blocks':results})
        print('staged',target,met,len(rows)-met,stage_fields.get('nnz'),flush=True)


if __name__=='__main__':
    main()
