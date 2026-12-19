#!/usr/bin/env python3
"""One bounded N[2,1] contraction using exact conditional mixed moments."""
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sys
import subprocess
import tempfile
import time
import numpy as np

import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_mixed_t2h2 as B
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_five_radical_euler as A

P=F.P
DIR=F.DIR
FILES={
 'p05_full32_nonminimal_metric_mixed_t2h2-20261203.json':
  '297780c8bf59ca2ca848ffca96f94be01ea430832fe9256004a27f22405a798b',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
 'p05_full32_metric_radial_switch_rule-20261203.json':
  'a13eae7a5725b49072bd3a86f695b1ce4f79c71ec014440601fedfd34f1bab07',
}


def pairings(positions):
    if not positions:
        yield ()
        return
    f,*r=positions
    for i,j in enumerate(r):
        for m in pairings(r[:i]+r[i+1:]):
            yield ((f,j),)+m


def moment_table():
    tab=Counter()
    for pairs in pairings(list(range(6))):
        weight=12 if (4,5) in pairs else -1
        for values in product(range(9),repeat=3):
            a=[None]*6
            for xyz,(i,j) in zip(values,pairs):
                a[i]=a[j]=xyz
            tab[tuple(a)]+=weight
    # E[n^4 |n|^0] after tracing m.m: three fourth pairing sums /99.
    for a in product(range(9),repeat=4):
        lhs=sum(tab[a+(j,j)] for j in range(9))
        rhs=8*13*sum(a[i]==a[j] and a[k]==a[l]
                    for (i,j),(k,l) in pairings(list(range(4))))
        assert lhs==rhs
    scale=pow(8*9*11*13,-1,P)
    return [a+(c*scale%P,) for a,c in sorted(tab.items()) if c]


def build(G,table):
    moves=[]
    for i in (0,1):
        for j in range(2,11):
            g=G[i]@G[j]
            assert (np.count_nonzero(g,axis=1)==1).all()
            assert not g[:16,:16].any() and not g[16:,16:].any()
            r=np.argmax(abs(g),axis=1)
            moves += [(int(u),int(g[x,u])) for x,u in enumerate(r)]
    seeds=[k+(v,) for k,v in sorted(S.initial().items())]
    rows=[*moves,(len(table),),*table,(len(seeds),),*seeds]
    return '\n'.join(' '.join(map(str,r)) for r in rows)+'\n'


def unpack(key):
    lam=tuple((key>>(32+5*j))&31 for j in range(3))
    theta=tuple(j for j in range(32) if (key>>j)&1)
    assert len(theta)==8
    return lam+theta+((key>>47)&31,)


def main():
    rec={}
    actual={}
    for f,h in FILES.items():
        b=(DIR/f).read_bytes()
        actual[f]=sha256(b).hexdigest()
        assert h is None or actual[f]==h
        rec[f]=json.loads(b)
    mixed,frame,switch=rec.values()
    for k,h in A.BINDS.items():
        if 'susy_euler_polynomial' not in k:
            assert sha256((A.R/k).read_bytes()).hexdigest()==h
    folder='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    tabla=moment_table()
    raw=build(G,tabla)
    cpp=Path(__file__).with_suffix('.cpp')
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='p05_mixed_six_') as tmp:
        exe=Path(tmp)/'merge'
        subprocess.run(['clang++','-O3','-std=c++17',str(cpp),'-o',str(exe)],check=True)
        lines=subprocess.run([str(exe)],input=raw,capture_output=True,
                             text=True,check=True).stdout.splitlines()
    parts=list(map(int,lines[0].split()))
    assert parts[0]==0
    bra={unpack(k):v for k,v in (map(int,x.split()) for x in lines[1:])}
    assert len(bra)==len(lines)-1
    print(f'merged in {time.monotonic()-start:.2f}s: {parts=} {len(bra)=}',file=sys.stderr,flush=True)
    requests,stats=F.residual_read(C,bra)
    print(f'starting full residual cofactor contraction: {stats=}',file=sys.stderr,flush=True)
    n,cache,verified=B.fast_metric(requests)
    normalized=-n*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
    axis=switch['axis_contribution_mod65521']
    weights={tuple(x):y for x,y in zip(switch['exponents_in_t2_h2'],switch['weights_mod65521'])}
    first=mixed['finite_comparison_numerator_t2h2']
    part=(axis+weights[1,1]*first+weights[2,1]*normalized)%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-mixed-t4h2-v1',
       'bound_receipt_sha256':actual,
       'gamma_merge_input_sha256':sha256(raw.encode()).hexdigest(),
       'prime':P,'nonzero_axis_moment_tuples':len(tabla),
       'patterns_by_double_slot_count':parts,
       'bra_terms_after_combining':len(bra),
       'raw_top_harmonic_request_counts':stats,
       'exact_integer_cofactor_crosschecks':verified,
       'cofactor_cache_stats':cache,
       'raw_numerator_t4h2':n,
       'finite_comparison_numerator_t4h2':normalized,
       'switch_rule_partial_sum':part,
       'scope':'One full-residual normalized numerator coefficient. Not the projected scalar or an image certificate.',
    },indent=2))

if __name__=='__main__':
    main()
