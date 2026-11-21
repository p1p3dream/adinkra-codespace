#!/usr/bin/env python3
"""Exact global R_28 test at the open covariant Maxwell pair."""

import argparse
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_top_metric import (
    FULL, I, P, SYM, SYM_ID, bit_labels, seal_inputs, wedge_sign,
)
from seal_corrected_line_generic_cubic_origin import coo
from solve_frozen_Maxwell_global_metric_bands import (
    exact_kernel, exact_metric_setup, gdiv, matmul,
)
from transport_frozen_Maxwell_receivers import digest

MASK28=tuple(FULL^sum(1<<a for a in q) for q in combinations(range(32),4))
WORDS={m:i for i,m in enumerate(MASK28)}
ANCHOR=np.array([1 if j==7 else 1j if j==8 else 0 for j in range(11)])
CHART=tuple(combinations_with_replacement([i for i in range(11) if i!=7],2))
N=len(CHART)*len(WORDS)


def chart_matrix(p=ANCHOR,pivot=7):
    R=np.zeros((66,55),dtype=np.complex128)
    chart=combinations_with_replacement([i for i in range(11) if i!=pivot],2)
    assert p[pivot]==1
    for k,(a,b) in enumerate(chart):
        for i,j,c in ((a,b,1),(pivot,b,-p[a]),(pivot,a,-p[b]),(pivot,pivot,p[a]*p[b])):
            R[SYM_ID[tuple(sorted((i,j)))],k]+=c
    return R


def raw_upper(data,v,p=ANCHOR,label=7):
    coords=data['stage']['cases']['H29p']['coordinate_basis']
    base=data['exact_kernel']['cases']['H29p']['kernel_basis']
    p=p@v
    assert [complex(a) for a in p]==[2 if i==label else 0 for i in range(11)]
    vals=sorted({(m,h) for m,h,k in coords if p[k]})
    ix={v:i for i,v in enumerate(vals)}
    x=np.zeros((len(vals),18),dtype=np.int64)
    scales=[]
    for j,vec in enumerate(base,1):
        den=lcm(*(d for _,_,d in vec))
        scales.append(den)
        for i,n,d in vec:
            m,h,k=coords[i]
            if p[k]:
                x[ix[m,h],j]+=int(p[k].real)*n*(den//d)
    return vals,x,scales


def make_stencil(coords,op,mode):
    # Integral Gaussian stencil. Each destination accumulation has a checked
    # L^1 norm, so subsequent column application cannot overflow signed i64.
    cI=[]; rI=[]; R=[]; J=[]
    spinop=[[[(k,int(c.real),int(c.imag)) for k,c in enumerate(op[d,h]) if c]
             for h in range(320)] for d in range(32)] if mode!='scale' else None
    for j,(word,h) in enumerate(coords):
        word=int(word)
        if mode=='scale':
            k=55*WORDS[word]
            for q,c in enumerate(op):
                if c:
                    cI.append(j);rI.append(k+q);R.append(int(c.real));J.append(int(c.imag))
            continue
        for d in bit_labels(FULL^word if mode=='wedge' else word):
            k=55*WORDS[word^(1<<d)]
            s=wedge_sign(d,word)
            for q,a,b in spinop[d][h]:
                cI.append(j);rI.append(k+q);R.append(s*a);J.append(s*b)
    cs,rs,ar,ai=(np.array(x,dtype=np.int64) for x in (cI,rI,R,J))
    bound=np.zeros(N,dtype=np.int64)
    np.add.at(bound,rs,np.abs(ar)+np.abs(ai))
    return cs,rs,ar,ai,int(bound.max(initial=0))


def apply(stencil,src):
    ci,ri,rcoef,icoef,norm=stencil
    assert norm*int(np.abs(src).max(initial=0))<2**62
    ans=[]
    for col in src.T:
        a,b=np.zeros(N,dtype=np.int64),np.zeros(N,dtype=np.int64)
        np.add.at(a,ri,rcoef*col[ci])
        np.add.at(b,ri,icoef*col[ci])
        ans.append({int(k):(int(a[k]),int(b[k])) for k in np.flatnonzero(a|b)})
    return ans


def set_rows(cols):
    keys=sorted(set().union(*cols))
    rows=[{} for _ in keys]
    ix={k:j for j,k in enumerate(keys)}
    for j,col in enumerate(cols):
        for k,v in col.items():
            rows[ix[k]][j]=v
    return keys,rows


def run(results,replay,upper_stage,upper_kernel,upper_metric,out):
    hashes,upper=seal_inputs(results,upper_stage,upper_kernel)
    mv=json.loads(upper_metric.read_text())
    assert mv['input_sha256']==hashes
    recv=replay/'received.json'
    C=json.loads(recv.read_text())
    V,den,A,B=exact_metric_setup(upper)
    R=chart_matrix()
    M=matmul(A,R)
    Bp=(B[7]+1j*B[8])
    con=matmul(Bp, M.reshape(32,320*55)).reshape(32,320,55)
    sc=np.array([2 if a==b==0 else -2 if a==b else 0 for a,b in SYM]) @ R
    ts,x,usc=raw_upper(upper,V)
    upper_stencil=make_stencil(ts,con,'contract')
    cols=apply(upper_stencil,x)
    maxbounds={'upper_H29':upper_stencil[-1]*int(np.abs(x).max(initial=0))}
    # For R_28, H31 cannot reach this band. Scalar p Psi30 has no derivative.
    assert not cols[0] and not cols[17]

    labels=[]
    for cap in C['cases']:
        label=cap['slot']
        f=replay/(label+'.npz')
        assert digest(f)==cap['received_sha256']
        a=np.load(f)
        coords=[(int(m),int(h)) for m,h,_ in a['coordinates']]
        mode='wedge' if label.startswith('H') else 'scale'
        stencil=make_stencil(coords,2*M if mode=='wedge' else 32*den*sc,mode)
        v=a['values']
        cols.extend(apply(stencil,v))
        maxbounds[label]=stencil[-1]*int(np.abs(v).max(initial=0))
        labels.extend((label,j) for j in range(cap['columns']))
    assert len(cols)==71
    keys,rows=set_rows(cols)
    lowrank,lowfree=exact_kernel(rows,71)
    choose=[]
    for _,R in mv['exact_nonzero_rows']:
        test={int(j):tuple(v) for j,v in R.items()}
        rank,_=exact_kernel(choose+[test],71)
        if rank>len(choose):
            choose.append(test)
            if rank==2:
                break
    assert len(choose)==2
    allrank,allfree=exact_kernel(choose+rows,71)

    # Take the already certified top witness (18*upper frame 1 + frame 2).
    # Both old source normalization factors differ from the live normalization
    # by the common factor 32*den, so this witness just needs that overall
    # rescaling back before applying the archived Maxwell readout.
    assert mv['column_multipliers_to_make_Gaussian_integer'][1]==32*den*usc[0]
    assert mv['column_multipliers_to_make_Gaussian_integer'][2]==32*den*usc[1]
    fixed=[]
    for r in rows:
        a,b=r.get(1,(0,0)),r.get(2,(0,0))
        w=18*a[0]+b[0],18*a[1]+b[1]
        j={k-18:v for k,v in r.items() if k>=18}
        if any(w):
            j[53]=w
        if j:
            fixed.append(j)
    f_rank,f_ker=exact_kernel(fixed,54)
    extension=None
    for y in f_ker:
        m={j:(Q(a),Q(b)) for j,a,b in y}
        if 53 in m:
            extension=[[j,*map(str,gdiv(c,m[53]))] for j,c in m.items() if j!=53]
            break
    # A different open isotropic direction checks the fixed old witness with
    # a different Riemann chart pivot and different Clifford contractions.
    p2=np.array([1 if j==5 else 1j if j==6 else 0 for j in range(11)])
    coords2,x2,_=raw_upper(upper,V,p2,5)
    B2=matmul(B[5]+1j*B[6],matmul(A,chart_matrix(p2,5)).reshape(32,320*55))
    t2=make_stencil(coords2,B2.reshape(32,320,55),'contract')
    p2res,=apply(t2,(18*x2[:,1]+x2[:,2])[:,None])
    assert not p2res
    # Archive the literal matrix; the compressed COO is a separate GPU replay.
    out.mkdir(parents=True,exist_ok=True)
    M=coo(out/'metric-R28.coo',
          [{r:(a+I*b)%P for r,(a,b) in enumerate((col.get(k,(0,0)) for k in keys)) if a or b}
           for col in cols],len(rows))
    (out/'metric-R28.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-open-pair-exact-R28-v1',
        input_sha256=dict(hashes,upper_metric=digest(upper_metric),received=digest(recv)),
        chart_pivot=7,complex_null_momentum={'7':['1','0'],'8':['0','1']},
        R_28_rank_over_Qi=lowrank,all_three_metric_bands_rank_over_Qi=allrank,
        exact_R28_nullspace=lowfree,
        exact_all_three_nullspace=allfree,
        exact_lower_correction_to_old_top_witness=extension,
        independent_fixed_witness_second_open_chart={'p_5':'1','p_6':'i',
                                                     'tested_R28_chart_cells':N,
                                                     'nonzero_R28_chart_cells':len(p2res)},
        exact_fixed_upper_extension_system_rank=f_rank,
        separate_metric_multiplier=32*den,lower_column_labels=labels,
        exact_scaled_word_rows=[(MASK28[k//55],k%55,r) for k,r in zip(keys,rows,strict=True)],
        coefficient_capacity_bounds=maxbounds,coo=M),
        separators=(',',':'),sort_keys=True)+'\n')
    print(len(rows),71,lowrank,allrank,'extends old top witness',extension is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','replay','upper_stage','upper_kernel','upper_metric','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.results,a.replay,a.upper_stage,a.upper_kernel,a.upper_metric,a.out)
