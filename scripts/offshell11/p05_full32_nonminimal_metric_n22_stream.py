#!/usr/bin/env python3
"""One bounded streamed N[2,2] contraction; no previous physical replay."""
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse,json,subprocess,sys,time
import numpy as np

import p05_full32_nonminimal_metric_n31_stream as T
import p05_full32_nonminimal_metric_mixed_t6h2 as M
import p05_full32_nonminimal_metric_mixed_t4h2 as Q
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_adjoint_action as X
import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_five_radical_euler as A

DIR,P=F.DIR,F.P
FILES={
 'p05_full32_nonminimal_metric_n31_stream-20261203.json':
  '63a4b59d3fc2262313cc22393b805722135e015dc35dbe5cb988a544eb04563a',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
 'p05_full32_metric_radial_switch_rule-20261203.json':
  'a13eae7a5725b49072bd3a86f695b1ce4f79c71ec014440601fedfd34f1bab07',
}
SCRIPT=Path(__file__).resolve()


def seed_quotient(subgroup,ker):
    out=Counter()
    for k,v in S.initial().items():
        mask=0
        for j in k:mask^=1<<j
        if any((mask&z).bit_count()%2 for z in ker):continue
        orbit={}
        for p,s in subgroup:
            target,coef=X.monomial([p[j] for j in k],1)
            sign=coef if coef==1 else -1
            for j in k:sign*=s[j]
            orbit.setdefault(target,set()).add(sign)
        key=min(orbit)
        if len(orbit[key])==1:
            F.push(out,key,v*next(iter(orbit[key])))
    return out


def build(G):
    a,b=[[(G[i]@G[j]) for j in range(2,11)] for i in (0,1)]
    K=G[0]@G[1]
    assert np.array_equal(K,np.diag([-1]*16+[1]*16))
    assert all(np.array_equal(g@h,-K) for g,h in zip(a,b))
    group,ker=M.group(G)
    seeds=seed_quotient(group,ker)
    assert 0<len(seeds)<=8
    # On the common denominator 80*9*11*13*15, color-exchange
    # invariance follows from the coefficient by cross-pair count.
    exchange=Counter()
    for pairing in Q.pairings(list(range(8))):
        cross=sum(i<4<=j for i,j in pairing)
        m_internal=sum(i>=4 for i,j in pairing)
        n_internal=sum(j<4 for i,j in pairing)
        weight=(195 if cross==0 else 0)-15*m_internal+3
        assert weight==(195 if cross==0 else 0)-15*n_internal+3
        assert weight=={0:168,2:-12,4:3}[cross]
        exchange[cross]+=1
    rows=[]
    for g in a+b:rows+=list(zip(*M.moves(g)))
    rows.append((len(group),len(ker)))
    for p,s in group:rows+=list(zip(p,s))
    rows.extend((k,) for k in ker)
    sizes=[]
    for degree,den in ((0,1),(2,9),(4,99),(6,1287)):
        tab=M.spherical(degree)
        if degree:
            check=M.spherical(degree-2)
            for key,w in check.items():
                assert sum(tab[key+(i,i)] for i in range(9))==(9+degree-2)*w
        inv=pow(den,-1,P)
        rows.append((len(tab),))
        rows.extend(k+(v*inv%P,) for k,v in sorted(tab.items()))
        sizes.append(len(tab))
    rows.append((len(seeds),))
    rows.extend(k+(v,) for k,v in sorted(seeds.items()))
    return '\n'.join(' '.join(map(str,row)) for row in rows)+'\n',dict(exchange),sizes,len(seeds)


def fold(root,memo,cap,count_limit,nseed):
    p=root/'folded-bra.txt'
    status=root/'folded-input.json'
    codehash=sha256(memo.encode()).hexdigest()
    if p.exists():
        d=json.loads(status.read_text())
        assert d['sha256']==T.hfile(p) and d['input_sha256']==codehash
        return p,d
    exe=root/'fold'
    subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_name('p05_full32_nonminimal_metric_n22_merge.cpp')),
                    '-o',str(exe)],check=True)
    st=time.monotonic()
    r=subprocess.run([str(exe),str(root),str(cap)],input=memo,stdout=subprocess.PIPE,text=True,check=True)
    head=r.stdout.split()
    assert head[0]=='done' and int(head[1])==nseed
    assert list(map(int,head[2:5]))==[nseed*x for x in (2520,2880,495)]
    paths=sorted(root.glob('bra-run-*.bin'))
    assert len(paths)==int(head[-1])
    generation=0
    while len(paths)>32:
        carried=[]
        for i in range(0,len(paths),32):
            part=root/f'bra-remerge-{generation:02}-{i//32:05}.bin'
            with part.open('wb') as f:
                for k,c in T.merged(paths[i:i+32]):f.write(T.ITEM.pack(k,c))
            carried.append(part)
        generation+=1
        paths=carried
    T.report(f'bra generation complete in {time.monotonic()-st:.2f}s: {head=}')
    tmp=p.with_suffix('.tmp')
    n=0
    with tmp.open('w') as f:
        f.write(' '.join(head)+'\n')
        for k,c in T.merged(paths):
            f.write(f'{k} {c}\n')
            n+=1
            if n>count_limit:break
    if n>count_limit:
        return None,{'status':'bra_count_limit','live_merge_cap':cap,
            'merged_bra_terms_lower_bound':n,'head':head,
            'input_sha256':codehash,'partial_bra_sha256':T.hfile(tmp)}
    tmp.replace(p)
    d={'status':'done','input_sha256':codehash,'sha256':T.hfile(p),'terms':n,'head':head,'bra_merge_passes':generation+1}
    T.atomic(status,d)
    return p,d


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workdir',required=True,type=Path)
    ap.add_argument('--bra-combined-limit',type=int,default=12000000)
    args=ap.parse_args()
    root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=True)
    lock=root/'exclusive.lock'
    with lock.open('x') as f:f.write('one N[2,2] continuation\n')
    try:
        rec={}
        for p,h in FILES.items():
            raw=(DIR/p).read_bytes()
            assert sha256(raw).hexdigest()==h
            rec[p]=json.loads(raw)
        assert rec[next(iter(FILES))]['switch_rule_partial_sum']==30227
        for k,h in A.BINDS.items():
            if 'susy_euler_polynomial' not in k:assert T.hfile(A.R/k)==h
        folder='h_spinor_1760_physical_join_v1';fname='device_report.json.basis.bin'
        G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        memo,mom_sym,sizes,nseed=build(G)
        bra,bmeta=fold(root,memo,200000,args.bra_combined_limit,nseed)
        d={'schema':'p05-full32-nonminimal-metric-n22-stream-v1','prime':P,
           'live_request_cap':T.CAP,'bound_receipt_sha256':FILES,
           'frame_exchange_pairing_classes':mom_sym,'spherical_table_sizes':sizes,
           'projected_input_seed_terms':nseed,'bra':bmeta}
        if bra is None:
            d['scope']='Stopped at the merged bra preflight cap; no coefficient.'
            print(json.dumps(d,indent=2));return
        T.report(f'completed external bra merge: {bmeta}')
        req,m=T.requests_once(root,bra,C)
        raw,checks,ran,mat=T.evaluate(root,req,m)
        old,frame,switch=rec.values()
        val=-raw*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
        sw={tuple(k):w for k,w in zip(switch['exponents_in_t2_h2'],switch['weights_mod65521'])}
        d.update(request_manifest=m,cofactor_checkpoints_sha256=ran,cofactor_matrices_sha256=mat,
                 integer_evaluator_checks=checks,raw_numerator_t4h4=raw,finite_comparison_numerator_t4h4=val,
                 switch_rule_partial_sum=(old['switch_rule_partial_sum']+sw[2,2]*val)%P,
                 scope='One full H-averaged N[2,2] contraction; not the projected scalar.')
        print(json.dumps(d,indent=2))
    finally:
        lock.unlink()

if __name__=='__main__':main()
