#!/usr/bin/env python3
"""Verify the exact compact-stabilizer identity for the last coupled D2 row."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np

import p05_full32_metric_d9_momentum_block_audit as A
import p05_full32_metric_top_chart as T

W = A.W
D = A.S.DIR
ZERO, ONE, I = W.ZERO, W.ONE, W.II


def matmul(A, B):
    a, b = A
    c, d = B
    return a@c-b@d, a@d+b@c


def iszero(A):
    return all(not np.any(a) for a in A)


def div_exact(A, n):
    assert all(not np.any(a % n) for a in A)
    return tuple(a//n for a in A)


def basis(G):
    """Columns of X are torus eigenvectors with squared length 64."""
    torus = [G[i]@G[j] for i,j in T.TORUS]
    x = np.zeros((32, 32), dtype=np.int64)
    y = x.copy()
    eye = np.eye(16, dtype=np.int64)
    for b in (0,16):
        for k, eps in enumerate(T.SIGN, b):
            r, s = eye.copy(), np.zeros_like(eye)
            for e, j in zip(eps,torus,strict=True):
                L = e*j[b:b+16,b:b+16]
                r, s = r+L@s, s-L@r
            v = int(np.flatnonzero(np.any(r!=0,axis=0)|np.any(s!=0,axis=0))[0])
            x[b:b+16,k], y[b:b+16,k] = r[:,v],s[:,v]
    X = x,y
    dual = x.T,-y.T
    r,s=matmul(dual,X)
    assert np.array_equal(r,64*np.eye(32,dtype=np.int64)) and not s.any()
    for j,L in enumerate(torus):
        e=np.array([q[j] for q in T.SIGN]*2)
        assert np.array_equal(L@x,-y*e) and np.array_equal(L@y,x*e)
    return torus,X,dual


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--certificate',type=Path,default=D/'p05_full32_metric_d9_momentum_d2_stabilizer-20261203.json')
    args=p.parse_args()
    cert=json.loads(args.certificate.read_bytes())
    prev=D/'p05_full32_metric_d9_momentum_block-20261203.json'
    assert W.digest(prev)==cert['block_sha256']
    old=json.loads(prev.read_bytes())
    assert old['D2']==[['0','0']]*5+[['0','-2'],['1','0'],['1','0']]
    assert old['rhs_read'][5:]==[['1406753/1039500','0'],['0','1406753/1039500'],['0','1406753/1039500']]
    assert old['gauge_minor']['determinant']==15196
    assert old['block_triangular_coupled_minor']==8949*15196%65521==32929
    assert old['cartan']['common_weights']==0

    fol='h_spinor_1760_physical_join_v1'
    binary='device_report.json.basis.bin'
    archive=W.S.A
    # This hash was used to bind the literal gamma/C bytes in the source.
    bound=A.S.read_bound()
    assert bound['bound_archives'][f'{fol}/{binary}']==cert['gamma_C_sha256']
    G,C=A.literal_clifford()
    assert np.array_equal(C.T,-C)
    eye=np.eye(32,dtype=np.int64)
    for i,g in enumerate(G):
        for j,h in enumerate(G):
            f=2*(-1 if i==0 else 1) if i==j else 0
            assert np.array_equal(g@h+h@g,f*eye)
    torus,X,dual=basis(G)
    psi=(eye[:,16],eye[:,18])  # a=e16+i e18
    H=(torus[0]+torus[1],torus[0]-torus[2],torus[3])
    for h,t in zip(H,((0,0),(0,0),(0,-1)),strict=True):
        r,s=matmul((h,np.zeros_like(h)),psi)
        assert np.array_equal(r,t[0]*psi[0]-t[1]*psi[1])
        assert np.array_equal(s,t[1]*psi[0]+t[0]*psi[1])

    # With Xi=X*/64, the saved row works in arguments 16 Xi e_j.
    assert cert['adapted_exterior_argument_scale']==16
    xr,xi=div_exact(dual,4)
    def arg(j,half):
        u,v=xr[16*half:16*(half+1),j],xi[16*half:16*(half+1),j]
        return {1<<i:(int(a),int(b)) for i,(a,b) in enumerate(zip(u,v)) if a or b}
    def weight(m,n,v):
        return tuple(sum(T.WGT[j][k] for j in W.word(m)+W.word(n)+(v,)) for k in range(3))
    surviving=tuple(cert['survivor_relative_weight'])
    assert surviving==(0,0,3)
    assert cert['radical']==[0,1,2,3,4,5] and cert['spectator']==20
    assert cert['D2_active_terms']==[[24,29,0,-2],[24,31,1,0],[26,29,1,0]]
    rad={0:ONE}
    for j in cert['radical']:
        rad=W.wedge(rad,arg(j,0))
    act={}
    for j,k,x,y in cert['D2_active_terms']:
        for q,c in W.wedge(arg(j,1),arg(k,1)).items():
            W.push(act,q,W.mul((x,y),c))
    spec=arg(cert['spectator'],1)
    target={}
    for m,a in rad.items():
        for n,b in act.items():
            for bit,c in spec.items():
                v=bit.bit_length()-1
                if weight(m,n,v)==surviving:
                    target[m,n,v]=W.mul(W.mul(a,b),c)
    assert len(target)==cert['nonzero_projected_D2_coefficients']==144

    def columns(U,block):
        k=16*block
        x,y=(v[k:k+16,k:k+16] for v in U)
        return [[(i,(int(x[i,j]),int(y[i,j]))) for i in range(16) if x[i,j] or y[i,j]]
                for j in range(16)]
    roots=[]
    for root in cert['roots']:
        r=np.zeros((32,32),dtype=np.int64)
        s=r.copy()
        for i,j,x,y in root['compact_terms']:
            assert 2<=i<j<=10
            K=G[i]@G[j]
            r+=x*K
            s+=y*K
        assert np.array_equal(r.T,-r) and np.array_equal(s.T,-s)
        assert iszero(matmul((r,s),psi))
        U=div_exact(matmul(matmul(dual,(r,s)),X),64)
        rr,ii=U
        for i,j in zip(*np.nonzero((rr!=0)|(ii!=0))):
            assert i//16==j//16
            assert tuple(x-y for x,y in zip(T.WGT[i%16],T.WGT[j%16]))==tuple(root['weight'])
        roots.append((columns(U,0),columns(U,1)))

    def exterior(m,M):
        d={}
        for j in W.word(m):
            u=m^(1<<j)
            for i,c in M[j]:
                if not u>>i&1:
                    W.push(d,u|1<<i,W.sm(T.sign_insert(u,j)*T.sign_insert(u,i),c))
        return d

    total={}
    used=set()
    mutation_difference=None
    for m,n,v,k,x,y in cert['relations']:
        assert m.bit_count()==6 and n.bit_count()==2 and 0<=m<65536 and 0<=n<65536 and 0<=v<16
        assert (m,n,v,k) not in used and (x,y)!=ZERO
        used.add((m,n,v,k))
        q,w=roots[k]
        row={}
        for b,c in exterior(m,q).items():
            W.push(row,(b,n,v),c)
        for b,c in exterior(n,w).items():
            W.push(row,(m,b,v),c)
        for b,c in w[v]:
            W.push(row,(m,n,b),c)
        assert row and all(weight(*key)==surviving for key in row)
        for key,c in row.items():
            W.push(total,key,W.mul((x,y),c))
        if mutation_difference is None:
            mutation_difference=row
    assert len(used)==322 and total==target and mutation_difference
    mutant=total.copy()
    for key,c in mutation_difference.items():
        W.push(mutant,key,c)
    assert len({k for k in total.keys()|mutant.keys() if total.get(k)!=mutant.get(k)})==len(mutation_difference)

    def g(x):
        return tuple(map(Fraction,x))
    target_e=old['rhs_read']
    d2_rhs=A.add(W.mul(g(x),g(y)) for x,y in zip(old['D2'],target_e,strict=True))
    assert d2_rhs==ZERO
    print(json.dumps(dict(certificate_sha256=W.digest(args.certificate),block_sha256=cert['block_sha256'],
          compact_line_projection=list(surviving),exact_generators=len(roots),relations=len(used),
          exact_nonzero_D2_coefficients=len(target),mutation_changed_coefficients=len(mutation_difference),
          D2_target=['0','0'],common_chart_minor=32929,all_91_coupled=True),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
