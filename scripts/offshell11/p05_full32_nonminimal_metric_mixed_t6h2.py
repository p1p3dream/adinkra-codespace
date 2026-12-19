#!/usr/bin/env python3
"""Bounded N[3,1] using conditional moments and a signed Spin(9) quotient."""
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse,json,subprocess,sys,tempfile,time
import numpy as np

import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_mixed_t2h2 as B
import p05_full32_nonminimal_metric_mixed_t4h2 as R
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=F.P,F.DIR
FILES={
 'p05_full32_nonminimal_metric_mixed_t4h2-20261203.json':'4fe6b9d2effb28f2dc7fce45fa620a5dc00bce733ab4c000b9644d7aec78c87f',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':'9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
 'p05_full32_metric_radial_switch_rule-20261203.json':'a13eae7a5725b49072bd3a86f695b1ce4f79c71ec014440601fedfd34f1bab07',
}


def spherical(n):
    data=Counter()
    for pairs in R.pairings(list(range(n))):
        for axes in product(range(9),repeat=n//2):
            w=[None]*n
            for a,(i,j) in zip(axes,pairs):w[i]=w[j]=a
            data[tuple(w)]+=1
    return data


def moves(G):
    p=tuple(map(int,np.argmax(abs(G),axis=1)))
    s=tuple(int(G[i,j]) for i,j in enumerate(p))
    assert all(abs(x)==1 for x in s)
    assert len(set(p))==32 and np.count_nonzero(G)==32
    return p,s


def group(G):
    L=[np.eye(32,dtype=np.int64)]
    for j in range(3,11):
        z=G[2]@G[j]
        assert np.array_equal(z.T@z,np.eye(32,dtype=np.int64))
        L += [a@z for a in L]
    reps={}
    signs=[]
    for a in L:
        p,s=moves(a)
        assert all((i<16)==(j<16) for i,j in enumerate(p))
        reps.setdefault(p,s)
        if p==tuple(range(32)):
            signs.append(sum(1<<i for i,z in enumerate(s) if z<0))
    assert len(reps)==len(signs)==16
    return [(p,s) for p,s in reps.items()], signs


def build(G):
    t4,t6=spherical(4),spherical(6)
    for u in product(range(9),repeat=4):
        assert sum(t6[u+(i,i)] for i in range(9))==13*t4[u]
    K=G[0]@G[1]
    assert np.array_equal(K,np.diag([-1]*16+[1]*16))
    U,V=[[(G[h]@G[j]) for j in range(2,11)] for h in (0,1)]
    assert all(np.array_equal(u@v,-K) for u,v in zip(U,V))
    subgroup,ker=group(G)
    d6=-pow(8*9*11*13,-1,P)
    d4=pow(8*9*11,-1,P)
    rows=[]
    for a in U+V:rows+=list(zip(*moves(a)))
    rows.append((len(subgroup),len(ker)))
    for p,s in subgroup:rows+=list(zip(p,s))
    rows.extend((k,) for k in ker)
    for data,scale in ((t6,d6),(t4,d4)):
        rows.append((len(data),))
        rows.extend(a+(c*scale%P,) for a,c in sorted(data.items()))
    seeds=[k+(v,) for k,v in sorted(S.initial().items())]
    rows.append((len(seeds),))
    rows.extend(seeds)
    return '\n'.join(' '.join(map(str,row)) for row in rows)+'\n',len(t6),len(t4)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--bra-cap',type=int,default=2000000)
    ap.add_argument('--request-cap',type=int,default=450000)
    args=ap.parse_args()
    rec={}
    for f,h in FILES.items():
        b=(DIR/f).read_bytes()
        assert sha256(b).hexdigest()==h
        rec[f]=json.loads(b)
    prev,frame,switch=rec.values()
    for k,h in A.BINDS.items():
        if 'susy_euler_polynomial' not in k:
            assert sha256((A.R/k).read_bytes()).hexdigest()==h
    folder='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    raw,n6,n4=build(G)
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='p05_mixed_eight_') as tmp:
        exe=Path(tmp)/'merge'
        subprocess.run(['clang++','-O3','-std=c++17',str(Path(__file__).with_suffix('.cpp')),
                        '-o',str(exe)],check=True)
        lines=subprocess.run([str(exe),str(args.bra_cap)],input=raw,stdout=subprocess.PIPE,
                             text=True,check=True).stdout.splitlines()
    status,*stats=lines[0].split()
    out={
       'schema':'p05-full32-nonminimal-metric-mixed-t6h2-v1',
       'bound_receipt_sha256':FILES,
       'gamma_merge_input_sha256':sha256(raw.encode()).hexdigest(),
       'prime':P,'axis_moment_tuples_six_and_four':[n6,n4],
       'bra_cap_per_seed':args.bra_cap,'cofactor_request_cap':args.request_cap,
       'merge_status':[status,*map(int,stats)],
    }
    if status!='done':
        out['scope']='Bounded spin-orbit merge stopped before the cofactor circuit; no coefficient.'
        print(json.dumps(out,indent=2));return
    assert int(stats[0])==8*420
    bra={R.unpack(k):v for k,v in (map(int,x.split()) for x in lines[1:])}
    assert len(bra)==len(lines)-1
    out['bra_terms_after_folding']=len(bra)
    print(f'merged in {time.monotonic()-start:.2f}s: {stats=} {len(bra)=}',file=sys.stderr,flush=True)
    requests,shapes=F.residual_read(C,bra)
    out['raw_top_harmonic_request_counts']=shapes
    print(f'bounded preflight: {shapes=}',file=sys.stderr,flush=True)
    if len(requests)>args.request_cap:
        out['scope']='Bounded cofactor preflight stopped before evaluating coefficients; no coefficient.'
        print(json.dumps(out,indent=2));return
    raw_value,cache,verified=B.fast_metric(requests)
    normalized=-raw_value*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
    weights={tuple(x):y for x,y in zip(switch['exponents_in_t2_h2'],switch['weights_mod65521'])}
    out.update(exact_integer_cofactor_crosschecks=verified,cofactor_cache_stats=cache,
               raw_numerator_t6h2=raw_value,finite_comparison_numerator_t6h2=normalized,
               switch_rule_partial_sum=(prev['switch_rule_partial_sum']+weights[3,1]*normalized)%P,
               scope='One full-residual normalized numerator coefficient. Not the projected scalar or an image certificate.')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
