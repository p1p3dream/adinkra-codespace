"""Keep only the symmetric mixed return equation, with the saved Hermitian Gram."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from p05_doublet_form_only_common_gram import combine
from p05_doublet_form_only_gram_relaxation import old
from p05_doublet_uncontracted_euler_first_bracket import adj, gram
from p05_six_full_signed_clifford_embedding import reduce_matrix
from p05_doublet_gauge_spin32 import I, ROOT, Z, eye, s, simp, zero
from p05_six_silent_one_form_exact import dm

pairs=list(combinations(range(8),2))
loc={u:i for i,u in enumerate(pairs)}


def target(f,b,K):
    fu=[x[:,12:] for x in f]; T={}
    for i in range(8):
        for j in range(i,8):
            T[i,j]=simp(K*(f[i]*b[i]-4*eye(80)) if i==j else K*(f[i]*b[j]+f[j]*b[i]))
    return {(i,j,k):dm(t)*dm(x) for (i,j),t in T.items() for k,x in enumerate(fu)}


def modular(V,T,p,r,full,binary,tmp):
    n=V[0].rows
    with (tmp/'in.bin').open('wb') as w:
        w.write(np.array([p,n,int(full)],dtype='<i4').tobytes())
        for v in V:w.write(np.ascontiguousarray(reduce_matrix(v.conjugate().T,p,r),dtype='<i4').tobytes())
        for i,j in [(a,a) for a in range(8)]+(pairs if full else []):
            for k in range(8):
                w.write(np.ascontiguousarray(reduce_matrix(T[i,j,k].to_Matrix(),p,r),dtype='<i4').tobytes())
    with (tmp/'stages.log').open('a') as log:
        log.write(f'prime={p} root={r} full={full}\n'); log.flush()
        subprocess.run([str(binary),str(tmp/'in.bin'),str(tmp/'out.bin')],check=True,stderr=log)
    o=np.fromfile(tmp/'out.bin',dtype='<i4')
    a=list(map(int,o[:6]))
    if a[0]:
        assert len(o)==2+28*n*32
        data=np.nonzero(o[2:])[0]
        return dict(ok=True,rank=a[1],v={int(i):int(o[i+2]) for i in data})
    assert len(o)==6+2*a[5]
    return dict(ok=False,rank=a[1],row=a[2],col=a[3],v=dict(zip(map(int,o[6::2]),map(int,o[7::2]))))


def check(V,G,f,T,d,full,meta):
    n=V[0].rows
    def unpack(k):
        p,q=divmod(k,80); ij,t=divmod(p,8); a,b=divmod(ij,8)
        return a,b,t,q
    ctr=0
    if meta[0]['consistent']:
        spl=[{} for _ in pairs]
        for ix,w in d.items():
            j,k=divmod(ix,32); z,l=divmod(j,n)
            spl[z][l,k]=w
        C={k:dm(s.SparseMatrix(n,32,v)) for k,v in zip(pairs,spl)}
        O=dm(Z(n,32)); S={}
        for i in range(8):
            for k in range(8):
                S[i,k]=C[i,k] if i<k else -C[k,i] if i>k else O
        u=[dm(v) for v in V]
        g=dm(G); fv=[dm(x[:,12:]) for x in f]
        P={ (i,k):-(u[i]*fv[k]) for i in range(8) for k in range(8)}
        Y={ik:g*x+S[ik] for ik,x in P.items()}
        ad=[dm(adj(v)) for v in V]
        for i in range(8):
            for k in range(8):
                assert (Y[i,k]+Y[k,i]-g*(P[i,k]+P[k,i])).is_zero_matrix
        for (i,j,k),t in T.items():
            if full or i==j:
                y=ad[j]*Y[i,k]
                z=ad[j]*S[i,k]
                if i!=j:y=y+ad[i]*Y[j,k];z=z+ad[i]*S[j,k]
                assert (z-t).is_zero_matrix and y.is_zero_matrix,(i,j,k)
                ctr+=1
        return dict(kind='common_slot_correction_in_dual_factor',entries=[
            [*pairs[ix//32//n],ix//32%n,ix%32,str(w)] for ix,w in sorted(d.items())],
            opposite_paired_block_checks=ctr,scalar_cells=ctr*80*32)
    h=meta[0]['col']; annihil={}; z=0
    av=[adj(v) for v in V]
    for ix,v in d.items():
        i,j,k,a=unpack(ix)
        assert i<=j and (full or i==j)
        z+=v*T[i,j,k].to_Matrix()[a,h]
        for x,y in [(i,j)]+([(j,i)] if i!=j else []):
            if x==k:continue
            ix0=loc[tuple(sorted((x,k)))]
            for (_,col),u in av[y][a,:].todok().items():
                jj=ix0*n+col
                annihil[jj]=annihil.get(jj,0)+(v*u if x<k else -v*u)
    assert all(s.expand(y)==0 for y in annihil.values())
    z=s.expand(z);assert z!=0
    return dict(kind='inconsistency',entries=[[*unpack(i),str(w)] for i,w in sorted(d.items())],
            form_column=h,nonzero_target_contraction=str(z))


def solve(V,G,f,T,full,bin_path,tmp):
    ps=(65521,65537); rows=[]; meta=[]
    for p in ps:
        j=next(j for j in range(p) if j*j%p==p-1)
        a=modular(V,T,p,j,full,bin_path,tmp);b=modular(V,T,p,-j,full,bin_path,tmp)
        lab=lambda x:(x['ok'],x['rank'],x.get('row'),x.get('col'))
        assert lab(a)==lab(b),(lab(a),lab(b))
        r={}; q={}
        for i in a['v'].keys()|b['v'].keys():
            u,v=a['v'].get(i,0),b['v'].get(i,0)
            x=(u+v)*pow(2,-1,p)%p;y=(u-v)*pow(2*j,-1,p)%p
            if x:r[i]=x
            if y:q[i]=y
        rows.append((r,q))
        meta.append(dict(prime=p,i_image=j,rank=a['rank'],consistent=a['ok'],row=a.get('row'),col=a.get('col')))
    assert all(meta[0][k]==meta[1][k] for k in ('rank','consistent','row','col')),meta
    d={}
    for i in set().union(*(a.keys() for row in rows for a in row)):
        x=combine([r.get(i,0) for r,_ in rows],ps);y=combine([q.get(i,0) for _,q in rows],ps)
        if x or y:d[i]=x+I*y
    return dict(rank_checks=meta,witness=check(V,G,f,T,d,full,meta))


def main():
    pr=argparse.ArgumentParser()
    pr.add_argument('--mode',choices=('diagonal','full'),default='diagonal')
    pr.add_argument('--workdir',type=Path)
    pr.add_argument('--verify',type=Path,help='substitute a saved correction without a search')
    a=pr.parse_args()
    f,b,K=old()
    V,G,h=gram(f);T=target(f,b,K)
    if a.verify:
        rec=json.loads(a.verify.read_text())
        assert rec['tuple_dim']==278 and rec['form_cols']==32 and rec['common_gram_sha256']==h
        stored=rec['result']['witness']
        assert stored['kind']=='common_slot_correction_in_dual_factor'
        vals={(loc[i,k]*278+r)*32+c:s.sympify(w) for i,k,r,c,w in stored['entries']}
        assert len(vals)==len(stored['entries'])
        res=check(V,G,f,T,vals,rec['mode']=='full',[{'consistent':True}])
        assert res==stored
        print(json.dumps(dict(verified_sha256=sha256(a.verify.read_bytes()).hexdigest(),
            exact_paired_blocks=res['opposite_paired_block_checks'],exact_scalar_cells=res['scalar_cells']),indent=2))
        return
    def run(tmp):
        tmp.mkdir(parents=True,exist_ok=True)
        binary=tmp/'sparse_dual'
        subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name('p05_doublet_uncontracted_euler_dual_sparse.cpp')), '-o',str(binary)],check=True)
        return solve(V,G,f,T,a.mode=='full',binary,tmp)
    if a.workdir:r=run(a.workdir)
    else:
        with tempfile.TemporaryDirectory(prefix='p05_dual_euler_') as p:r=run(Path(p))
    root=ROOT/'docs/11d-offshell-work/P05'
    first=sha256((root/'p05_doublet_uncontracted_euler_first_bracket-20261202.json').read_bytes()).hexdigest()
    assert first=='d4bf7349ad8db6b132089a154607d9976fb2cb498c98e3e9dd5d622e55b53120'
    print(json.dumps(dict(schema='p05-six-uncontracted-euler-dual-freedom-v1',common_gram_sha256=h,first_bracket_receipt_sha256=first,
      mode=a.mode,tuple_dim=278,form_cols=32,free_antisymmetric_slot_count=28,
      scope='fixed old rays and active Euler carrier with silent ordinary dual; saved Hermitian witness and its nondegenerate enlargement',
      result=r),indent=2))


if __name__=='__main__':main()
