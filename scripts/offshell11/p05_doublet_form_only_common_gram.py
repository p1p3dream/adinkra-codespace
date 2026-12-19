"""Common paired Gram on the 278-dimensional metric-only D-tuple relaxation."""
from hashlib import sha256
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from p05_doublet_form_only_gram_relaxation import old
from p05_doublet_dirac_quadratic_ward import exact_kernel, reconstruct
from p05_doublet_euler_dressed_ward import row_conditions
from p05_six_full_signed_clifford_embedding import reduce_matrix
from p05_doublet_gauge_spin32 import ROOT, I, eye, s, simp, zero
from p05_six_silent_one_form_exact import dm


def bind():
    f,b,K=old()
    M=row_conditions([a[:,:12] for a in f])
    N,mods=exact_kernel(M)
    assert N.cols==278 and (dm(M.conjugate())*dm(N.conjugate())).is_zero_matrix
    V=[N[80*i:80*(i+1),:].T for i in range(8)]
    T={}
    for i in range(8):
        for j in range(i,8):
            T[i,j]=simp(-K*(4*eye(80)-f[i]*b[i])) if i==j else simp(K*(f[i]*b[j]+f[j]*b[i]))
            assert T[i,j].conjugate().T==T[i,j]
    return V,T,mods


def modular(V,T,p,root,full,bin_path,tmp):
    n=V[0].rows
    A=[reduce_matrix(v,p,root) for v in V]; B=[reduce_matrix(v,p,-root) for v in V]
    with (tmp/'in.bin').open('wb') as f:
        f.write(np.array([p,n,int(full)],dtype='<i4').tobytes())
        for v in A+B:f.write(np.ascontiguousarray(v.T,dtype='<i4').tobytes())
        for (i,j),v in T.items():
            if full or i==j:f.write(np.ascontiguousarray(reduce_matrix(v,p,root),dtype='<i4').tobytes())
    with (tmp/'stages.log').open('a') as log:
        log.write(f'prime={p} root={root} full={full}\n')
        log.flush()
        subprocess.run([str(bin_path),str(tmp/'in.bin'),str(tmp/'out.bin')],check=True,stderr=log)
    x=list(map(int,np.fromfile(tmp/'out.bin',dtype='<i4')))
    if x[0]:
        assert len(x)==2+n*n
        return dict(ok=True,rank=x[1],v=dict((i,u) for i,u in enumerate(x[2:]) if u))
    assert len(x)==5+2*x[4]
    return dict(ok=False,rank=x[1],stop=x[2],residual=x[3],v=dict(zip(x[5::2],x[6::2])))


def combine(xs,ps):
    val,mod=0,1
    for x,p in zip(xs,ps):
        val+=mod*((x-val)*pow(mod,-1,p)%p);mod*=p
    return reconstruct(val,mod)


def verify_gram(V,T,full,G):
    n=V[0].rows
    assert G.shape==(n,n)
    g=dm(G); pv=[dm(a) for a in V]; mv=[dm(a.conjugate().T) for a in V]
    checked=[]
    for (i,j),target in T.items():
        if full or i==j:
            a=mv[i]*g*pv[j]
            if i!=j:a=a+mv[j]*g*pv[i]
            assert (a-dm(target)).is_zero_matrix,(i,j)
            checked.append((i,j))
    return checked


def solve(V,T,full,bin_path,tmp):
    ps=(65521,65537)
    rows=[]; meta=[]
    for p in ps:
        j=next(j for j in range(p) if j*j%p==p-1)
        a=modular(V,T,p,j,full,bin_path,tmp); b=modular(V,T,p,-j,full,bin_path,tmp)
        assert a['ok']==b['ok'] and a['rank']==b['rank'] and a.get('stop')==b.get('stop'), (a['rank'],b['rank'],a.get('stop'),b.get('stop'))
        r={}; q={}
        for i in a['v'].keys()|b['v'].keys():
            u,v=a['v'].get(i,0),b['v'].get(i,0)
            x=(u+v)*pow(2,-1,p)%p;y=(u-v)*pow(2*j,-1,p)%p
            if x:r[i]=x
            if y:q[i]=y
        rows.append((r,q))
        meta.append(dict(prime=p,i_image=j,rank=a['rank'],consistent=a['ok'],stop=a.get('stop')))
    assert meta[0]['consistent']==meta[1]['consistent'] and meta[0]['rank']==meta[1]['rank'] and meta[0]['stop']==meta[1]['stop'],meta
    d={}
    for i in set().union(*(a.keys() for row in rows for a in row)):
        x=combine([r.get(i,0) for r,_ in rows],ps)
        y=combine([q.get(i,0) for _,q in rows],ps)
        if x or y:d[i]=x+I*y
    n=V[0].rows
    if meta[0]['consistent']:
        G=s.SparseMatrix(n,n,{divmod(i,n):v for i,v in d.items()})
        verify_gram(V,T,full,G)
        out=dict(kind='common_Gram',matrix_shape=[n,n],entries=[[i//n,i%n,str(v)] for i,v in sorted(d.items())])
    else:
        # Reconstruct the dependence on complete square/polarized cells,
        # then certify annihilation for every Gram entry over Q(i).
        o={}; hit=0
        for ix,mul in d.items():
            ij,k=divmod(ix,6400); i,j=divmod(ij,8); r,c=divmod(k,80)
            assert i<=j and (full or i==j)
            a=V[i][:,r].conjugate()*V[j][:,c].T
            if i!=j:a=a+V[j][:,r].conjugate()*V[i][:,c].T
            for t,x in a.todok().items():o[t]=o.get(t,0)+mul*x
            hit+=mul*T[i,j][r,c]
        assert all(s.expand(x)==0 for x in o.values())
        hit=s.expand(hit); assert hit!=0
        out=dict(kind='inconsistency',entries=[[i//6400//8,i//6400%8,i%6400//80,i%80,str(v)] for i,v in sorted(d.items())],
                 nonzero_target_contraction=str(hit))
    return dict(rank_checks=meta,witness=out)


def main():
    pr=argparse.ArgumentParser()
    pr.add_argument('--mode',choices=('diagonal','full'),default='diagonal')
    pr.add_argument('--workdir',type=Path)
    pr.add_argument('--verify',type=Path,help='check a saved common Gram without any Gram search')
    arg=pr.parse_args()
    root=ROOT/'docs/11d-offshell-work/P05'
    sha=sha256((root/'p05_doublet_form_only_gram_relaxation-20261202.json').read_bytes()).hexdigest()
    assert sha=='9a8e24a83ab1d9450c17c68e16163ae6d2619b28b2fb9eebf9d67db470f7e8ca'
    V,T,mods=bind()
    if arg.verify:
        d=json.loads(arg.verify.read_text())
        assert d['prior_receipt_sha256']==sha and d['tuple_space_dim']==278
        w=d['result']['witness']; assert w['kind']=='common_Gram' and w['matrix_shape']==[278,278]
        G=s.SparseMatrix(278,278,{(i,j):s.sympify(c) for i,j,c in w['entries']})
        assert G.nnz()==len(w['entries'])
        full=d['mode']=='full'
        pairs=verify_gram(V,T,full,G)
        Gs=simp((G+G.conjugate().T)/2)
        assert Gs==Gs.conjugate().T and verify_gram(V,T,full,Gs)==pairs
        print(json.dumps(dict(verified_sha256=sha256(arg.verify.read_bytes()).hexdigest(),
              exact_diagonals=sum(i==j for i,j in pairs),exact_polarized=sum(i!=j for i,j in pairs),
              hermitian_witness_via_average=True),indent=2))
        return
    def run(tmp):
        tmp.mkdir(parents=True,exist_ok=True)
        bin_path=tmp/'sparse_gram'
        subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name('p05_doublet_form_only_gram_sparse.cpp')), '-o',str(bin_path)],check=True)
        return solve(V,T,arg.mode=='full',bin_path,tmp)
    if arg.workdir:result=run(arg.workdir)
    else:
        with tempfile.TemporaryDirectory(prefix='p05_gram_') as t:result=run(Path(t))
    print(json.dumps(dict(schema='p05-six-metric-only-common-gram-v1',prior_receipt_sha256=sha,
        mode=arg.mode,tuple_space_dim=278,tuple_rank_checks=mods,result=result),indent=2))


if __name__=='__main__':main()
