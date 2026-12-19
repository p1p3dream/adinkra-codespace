#!/usr/bin/env python3
"""Stage exact quadratic prolongation of the linear right-supercharge relations."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from seal_frozen_null_right_charge_bridges import kernel, rref
from stage_frozen_Maxwell_top_intertwiners import action_basis
from stage_frozen_Maxwell_B5_endpoint import dual

D=32
N=11


def choices(k):
    return tuple(sum(1<<a for a in x) for x in combinations(range(N),k))


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y,strict=True))


def weight(m,spin,vw,sw):
    ans=list(sw[spin])
    for a in range(N):
        if m>>a&1:
            for j in range(5): ans[j]+=vw[a][j]
    return tuple(ans)


def gauss(a,p,i):
    # These matrices have only small dyadic Gaussian coefficients. Find the
    # common exact denominator before modular conversion.
    d=next(d for d in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096)
           if np.array_equal(a*d,(a*d).round()))
    return (np.int64((d*a).real)+i*np.int64((d*a).imag))*pow(d,-1,p)%p


def masks(m):
    return [a for a in range(N) if m>>a&1]


def sg(m,a):
    return (-1)**(m&((1<<a)-1)).bit_count()


def grouped(k,vw,sw):
    out=defaultdict(list)
    for m in choices(k):
        for s in range(D):
            w=weight(m,s,vw,sw)
            out[w].append((m,s))
    return out


def add(row,k,v,p):
    v=(row.get(k,0)+int(v))%p
    if v: row[k]=v
    else: row.pop(k,None)


def prepare(fixture,p,i,release=()):
    assert i*i%p==p-1 and len(set(release))==len(release)
    raw=json.loads(fixture.read_text())
    sw,vw,_,_,s,v,_=action_basis(raw)
    G=np.zeros((N,D,D),dtype=np.int64)
    C=np.zeros((D,D),dtype=np.int64)
    for a,g in enumerate(raw['gamma_columns']):
        for j,(k,c) in enumerate(g): G[a,k,j]=c
    for j,(k,c) in enumerate(raw['C_inverse_columns']): C[k,j]=-c
    eta=np.array([-1]+[1]*10)
    E=G*eta[:,None,None]
    vv=v.T@np.diag(eta)@v
    vinv=vv/np.sum(vv*vv,axis=1)[:,None]
    assert np.array_equal(vv@vinv,np.eye(N))
    gu=dual(s)@np.einsum('ab,aij->bij',v,E)@s
    gl=np.einsum('ab,bij->aij',vinv,gu)
    assert all(sw[r]==plus(sw[c],vw[a]) for a,r,c in np.argwhere(gu!=0))
    assert all(plus(sw[r],vw[a])==sw[c] for a,r,c in np.argwhere(gl!=0))
    gt,gw=gauss(gu,p,i),gauss(gl,p,i)
    # The covector bracket is sent to the algebra's spin module using the
    # invariant skew identification of S* with S on each charge index.
    inv=C.T
    assert np.array_equal(C@inv,np.eye(D))
    bracket=inv@(C@G)@inv.T
    d=dual(s)
    bracket=d@bracket@d.T
    pairs=tuple(combinations_with_replacement(range(D),2))
    by_pair_weight=defaultdict(list)
    for a,b in pairs:by_pair_weight[plus(sw[a],sw[b])].append((a,b))
    B=gauss(bracket,p,i)
    rel={}
    for w,L in by_pair_weight.items():
        b=B[:,tuple(x[0] for x in L),tuple(x[1] for x in L)]
        a,r=rref(b,p)
        assert len(r)==int(w in vw)
        if len(r):
            j=r[0]
            rel[w]=(L[j],{x:int(z) for x,z in zip(L,a[0],strict=True) if z and x!=L[j]})
    assert len(rel)==11
    G4=grouped(4,vw,sw)
    pieces=defaultdict(list)
    sizes={}
    for degree in (2,*release):
        src=grouped(degree,vw,sw)
        dst=grouped(degree-1,vw,sw) if degree else {}
        t_rank=t_in=t_out=w_inj=0
        for w,cols in src.items():
            rows=dst.get(w,[])
            lookup={x:j for j,x in enumerate(rows)}
            Z=np.zeros((len(rows),len(cols)),dtype=np.int64)
            for j,(m,c) in enumerate(cols):
                for a in masks(m):
                    for r in np.flatnonzero(gt[a,:,c]):
                        Z[lookup[(m^(1<<a),int(r))],j]+=sg(m,a)*gt[a,r,c]
            K=kernel(Z,p)
            assert len(cols)-K.shape[1]==len(rows)
            t_rank+=len(rows);t_in+=len(cols);t_out+=K.shape[1]
            def wedge(a0):
                ret={}
                for (m,s0),c in a0.items():
                    for a in range(N):
                        if m>>a&1: continue
                        h=m|(1<<a)
                        for r in np.flatnonzero(gw[a,:,s0]):
                            add(ret,(h,int(r)),sg(m,a)*c*gw[a,r,s0],p)
                return ret
            values=[]
            for col in K.T:
                v0={x:int(z) for x,z in zip(cols,col,strict=True) if z}
                for _ in range(4-degree): v0=wedge(v0)
                values.append(v0)
            for val in values:
                assert all(weight(m,s0,vw,sw)==w for m,s0 in val)
            if not values: continue
            IW=np.array([[val.get(k,0) for val in values] for k in G4[w]],dtype=np.int64)
            assert len(rref(IW,p)[1])==len(values)
            w_inj+=len(values)
            for j in range(D):
                pieces[plus(w,sw[j])].extend((j,x) for x in values)
        sizes[degree]=(t_in,t_rank,t_out,w_inj)
    assert sizes[2]==(1760,352,1408,1408)
    if release:
        expected={0:32,1:320,3:3520,4:5280}
        assert all(sizes[d][2]==sizes[d][3]==expected[d] for d in release)
        # Fix the spectator charge to spin index zero. Translating all
        # weights by its Cartan weight gives exactly one test per combined
        # permitted first-charge weight, with no redundant elimination.
        for cols in pieces.values():
            block=[r for j,r in cols if j==0]
            if not block:
                continue
            rows=sorted({k for r in block for k in r})
            A=np.array([[r.get(k,0) for k in rows] for r in block],dtype=np.int64)
            assert len(rref(A,p)[1])==len(block)
    return pieces, rel, sw, sizes[2]


def build(fixture,path,p,i,cubic_exterior=False,cubic_full=False,release=()):
    pieces,rel,sw,(t_in,t_rank,t_out,w_inj)=prepare(fixture,p,i,release)
    if release: assert not cubic_full
    # Weyl group permutes and flips the five Cartan coordinates. Only the
    # dominant representative is eliminated; count each full weight orbit.
    dominant=lambda w:tuple(sorted(map(abs,w),reverse=True))
    orbits=defaultdict(list)
    for k,v0 in pieces.items():orbits[dominant(k)].append((k,len(v0)))
    path.mkdir(parents=True,exist_ok=True)
    jobs=[]; blobs=[]
    for w,oo in sorted(orbits.items()):
        cols=pieces[w]
        assert all(n==len(cols) for k,n in oo)
        temp=[]
        for a,fc in cols:
            out={}
            for (m,b),val in fc.items():
                ab=(min(a,b),max(a,b))
                scal=2 if a==b else 1
                piv,replace=rel.get(plus(sw[a],sw[b]),(None,{}))
                if ab==piv:
                    for (c,d0),coef in replace.items():add(out,(m,c,d0),-coef*val*scal,p)
                else:add(out,(m,*ab),scal*val,p)
            temp.append(out)
        rows=sorted(set().union(*(t.keys() for t in temp)))
        lut={x:j for j,x in enumerate(rows)}
        Z=np.zeros((len(rows),len(cols)),dtype='<i4')
        for j,co in enumerate(temp):
            for x,y in co.items():Z[lut[x],j]=y
        f=path/('block-%03d.npy'%len(jobs));np.save(f,Z)
        jobs.append(dict(weight=w, orbit=len(oo), candidates=len(cols), rows=len(rows),
                         nonzero=int(np.count_nonzero(Z)), operand=f.name, sha256=sha256(f.read_bytes()).hexdigest()))
        blobs.append(Z.T.copy())
        print(w,len(oo),Z.shape,flush=True)
    size=sum(x['candidates']*x['orbit'] for x in jobs)
    assert size==sum(map(len,pieces.values()))
    if not release: assert size==45056
    assert len(pieces)==sum(x['orbit'] for x in jobs)
    with (path/'batch.bin').open('wb') as f:
        f.write(struct.pack('<8sII',b'FKPRMR01',len(blobs),sum(x.size for x in blobs)))
        offset=0
        for x in blobs:
            assert all(x.shape)
            f.write(struct.pack('<III',offset,*x.shape))
            offset+=x.size
        for x in blobs:x.tofile(f)
    file=path/'batch.bin'
    (path/'stage.json').write_text(json.dumps(dict(schema='11d-selected-shell-right-degree-two-prolongation-v1',
        fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),prime=p,imag=i,jobs=jobs,
        bracket_vector_rank=len(rel),trace_domain=t_in,trace_rank=t_rank,trace_kernel=t_out,
        wedge_square_injection=w_inj,candidate_dimension=size,released_clifford_orders=release,
        binary_sha256=sha256(file.read_bytes()).hexdigest()),indent=2,sort_keys=True)+'\n')

    if cubic_exterior:
        exterior_cube(fixture,path/'exterior-cubic',p,i,pieces,sw,not release)
    if cubic_full:
        full_cube(fixture,path/'full-cubic',p,i,pieces,sw,rel)


def matrix(cols,p):
    rows=sorted(set().union(*(c.keys() for c in cols)))
    idx={x:j for j,x in enumerate(rows)}
    a=np.zeros((len(rows),len(cols)),dtype=np.int64)
    for j,c in enumerate(cols):
        for k,x in c.items(): a[idx[k],j]=x
    return a


def exterior_two_basis(cols,p):
    sym=[]
    for a,fc in cols:
        r={}
        for (m,b),val in fc.items():
            add(r,(m,min(a,b),max(a,b)),val*(2 if a==b else 1),p)
        sym.append(r)
    K=kernel(matrix(sym,p),p)
    result=[]
    for k in K.T:
        row={}
        for c,(a,fc) in zip(k,cols,strict=True):
            if not c:continue
            for (m,b),val in fc.items():add(row,(m,b,a),c*val,p)
        assert all(a!=b and row[m,b,a]==p-c for (m,a,b),c in row.items())
        result.append(row)
    return result


def exterior_cube(fixture,path,p,i,pieces,sw,baseline=True):
    dominant=lambda w:tuple(sorted(map(abs,w),reverse=True))
    possible={plus(w,s) for w in pieces for s in sw}
    orbits=defaultdict(list)
    for w in possible:orbits[dominant(w)].append(w)
    # Only weights that can feed a chosen dominant cubic output are needed.
    need={plus(w,tuple(-c for c in s)) for w in orbits for s in sw}
    S={w:exterior_two_basis(pieces[w],p) for w in sorted(set(pieces)&need)}
    for w,cols in S.items():
        assert len(cols)==len(S[dominant(w)])
    dim_two=sum(len(S[dominant(w)]) for w in pieces)
    if baseline: assert dim_two==1144
    path.mkdir(parents=True,exist_ok=True)
    jobs=[];blobs=[]
    for w,oo in sorted(orbits.items()):
        cols=[(a,r) for a,s in enumerate(sw)
              for r in S.get(plus(w,tuple(-c for c in s)),())]
        if not cols:continue
        temp=[]
        for a,fc in cols:
            out={}
            # The first two charges already anticommute. Impose the same
            # on the last two, holding the first fixed.
            for (m,b,c),val in fc.items():
                add(out,(m,b,min(a,c),max(a,c)),val*(2 if a==c else 1),p)
            temp.append(out)
        Z=matrix(temp,p)
        f=path/('block-%03d.npy'%len(jobs));np.save(f,Z.astype('<i4'))
        jobs.append(dict(weight=w,orbit=len(oo),candidates=len(cols),rows=len(Z),
                         nonzero=int(np.count_nonzero(Z)),operand=f.name,sha256=sha256(f.read_bytes()).hexdigest()))
        blobs.append(Z.T.astype('<i4').copy())
        print('exterior cube',w,len(oo),Z.shape,flush=True)
    assert sum(x['candidates']*x['orbit'] for x in jobs)==dim_two*32
    with (path/'batch.bin').open('wb') as f:
        f.write(struct.pack('<8sII',b'FKPRMR01',len(blobs),sum(x.size for x in blobs)))
        offset=0
        for x in blobs:
            assert all(x.shape)
            f.write(struct.pack('<III',offset,*x.shape))
            offset+=x.size
        for x in blobs:x.tofile(f)
    (path/'stage.json').write_text(json.dumps(dict(
        schema='11d-selected-shell-right-exterior-cubic-prolongation-v1',prime=p,imag=i,
        fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),jobs=jobs,
        checked_exterior_degree_two_weights=len(S),exterior_degree_two_dim=dim_two,
        candidate_dimension=32*dim_two,binary_sha256=sha256((path/'batch.bin').read_bytes()).hexdigest()),
        indent=2,sort_keys=True)+'\n')

def full_two_basis(cols,sw,rel,p):
    paired=[]
    for a,fc in cols:
        out={}
        for (m,b),val in fc.items():
            ab=(min(a,b),max(a,b))
            scal=2 if a==b else 1
            piv,replace=rel.get(plus(sw[a],sw[b]),(None,{}))
            if ab==piv:
                for (c,d),x in replace.items(): add(out,(m,c,d),-x*val*scal,p)
            else:add(out,(m,*ab),val*scal,p)
        paired.append(out)
    K=kernel(matrix(paired,p),p)
    result=[]
    for k in K.T:
        c={}
        for x,(a,fc) in zip(k,cols,strict=True):
            if not x:continue
            for (m,b),y in fc.items():add(c,(m,b,a),x*y,p)
        # Read the eleven normalized vector coordinates in the first pair.
        y={}
        for (m,a,b),x in c.items():
            w=plus(sw[a],sw[b])
            ab=(min(a,b),max(a,b))
            if ab==rel.get(w,(None,{}))[0]:
                add(y,(m,w),x*(2 if a==b else 1),p)
        result.append((c,y))
    return result


def full_cube(fixture,path,p,i,pieces,sw,rel):
    dominant=lambda w:tuple(sorted(map(abs,w),reverse=True))
    orbits=defaultdict(list)
    for w in {plus(w,s) for w in pieces for s in sw}:orbits[dominant(w)].append(w)
    need={plus(w,tuple(-c for c in s)) for w in orbits for s in sw}
    S={w:full_two_basis(pieces[w],sw,rel,p) for w in sorted(set(pieces)&need)}
    for w,cols in S.items():
        assert len(cols)==len(S[dominant(w)])
    assert sum(len(S[dominant(w)]) for w in pieces)==4147
    path.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for w,oo in sorted(orbits.items()):
        cols=[(a,r,y) for a,s in enumerate(sw)
              for r,y in S.get(plus(w,tuple(-c for c in s)),())]
        if not cols:continue
        temp=[]
        for a,fc,y in cols:
            out={}
            # In the PBW expansion of an ordered triple, the sum symmetric
            # in the last two slots is the same vector coefficient extracted
            # from the first two slots, with the untouched charge moved.
            for (m,b,c),val in fc.items():
                add(out,(m,b,min(a,c),max(a,c)),val*(2 if a==c else 1),p)
            for (m,k),x in y.items():
                piv,remain=rel[k]
                add(out,(m,a,*piv),-x,p)
                for (b,c),z in remain.items():add(out,(m,a,b,c),-x*z,p)
            temp.append(out)
        rows=sorted(set().union(*(c.keys() for c in temp)))
        idx={v:j for j,v in enumerate(rows)}
        f=path/('block-%03d.coo'%len(jobs))
        with f.open('wb') as stream:
            stream.write(struct.pack('<8sQ',b'FKRCOO01',sum(len(c) for c in temp)))
            for j,c in enumerate(temp):
                words=sorted((((j*len(rows)+idx[v])<<16)|x) for v,x in c.items())
                np.asarray(words,dtype='<u8').tofile(stream)
        jobs.append(dict(weight=w,orbit=len(oo),candidates=len(cols),rows=len(rows),
            operand=f.name,sha256=sha256(f.read_bytes()).hexdigest()))
        print('full PBW cube',w,len(oo),len(rows),len(cols),flush=True)
    assert sum(x['candidates']*x['orbit'] for x in jobs)==132704
    (path/'stage.json').write_text(json.dumps(dict(
        schema='11d-selected-shell-right-full-cubic-prolongation-v1',prime=p,imag=i,
        fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),jobs=jobs,
        checked_degree_two_weights=len(S),degree_two_dim=4147,
        candidate_dimension=132704),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture',type=Path);parser.add_argument('path',type=Path)
    parser.add_argument('--p',type=int,default=257);parser.add_argument('--i',type=int,default=16)
    parser.add_argument('--cubic-exterior',action='store_true')
    parser.add_argument('--cubic-full',action='store_true')
    parser.add_argument('--release',type=int,choices=(0,1,3,4),nargs='*',default=[])
    build(**vars(parser.parse_args()))
