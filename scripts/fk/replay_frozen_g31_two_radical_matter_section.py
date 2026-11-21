#!/usr/bin/env python3
"""Exact all-order input witness for a transverse flat three-form on grade 31."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum
from check_frozen_null_socle_source_preimage import get_chart, PLAN_SHA, templates
from check_frozen_null_source_high_grades import formal_A3_matrix
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from replay_frozen_full_null_physical_lift import quotient_psi
from solve_descendant_prolongations import echelon,kernel_maps
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word

TOP=(1<<16)-1


def raw_action(seq,r,m,z):
    for d in reversed(seq):
        if d>=16:
            b=1<<(d-16)
            if r&b:
                return
            s=(-1)**((r&(b-1)).bit_count())
            r^=b
            z=(s*z[0],s*z[1])
        else:
            j=m^(1<<(d//2))
            u,c=derivative(d,j)
            assert u==m
            s=(-1)**(r.bit_count())
            z=mul(z,(s*c[0],s*c[1]))
            m=j
    return r,m,z


def kernel_lift(m):
    nz=[set(np.flatnonzero(i).tolist()) for i in m]
    inz=[set(np.flatnonzero(i).tolist()) for i in m.T]
    rows={0}
    while True:
        cols=set().union(*(nz[i] for i in rows))
        nxt=set().union(*(inz[i] for i in cols))
        if nxt==rows:
            break
        rows=nxt
    cs=sorted(cols)
    equations=[]
    for i in sorted(rows):
        r={v:int(m[i,j]) for v,j in enumerate(cs) if m[i,j]}
        if i==0:r[len(cs)]=-1
        equations.append(r)
    sy=echelon(equations)
    free,k=kernel_maps(sy,len(cs)+1)
    assert len(cs) in free
    x={j:k[c].get(len(cs),Q(0)) for c,j in enumerate(cs)}
    x={j:z for j,z in x.items() if z}
    den=lcm(*(q.denominator for q in x.values()))
    num=[0]*m.shape[1]
    for j,z in x.items():
        q=den*z
        assert q.denominator==1
        num[j]=q.numerator
    y=[sum(int(r[j])*num[j] for j in np.flatnonzero(r) if num[j]) for r in m]
    assert y[0]==den and not any(y[1:])
    return num,den,len(rows),len(cs)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    d=a.results/"physical-fk-pure-primitive-source-20261119"
    cl=json.loads((d/'null-clifford-section-complete-fixture.json').read_bytes())
    metric=json.loads((d/'null-metric-clifford-fixture.json').read_bytes())
    plan=d/'strict-A3-formal-plan.bin'
    assert sha(plan)==PLAN_SHA
    wire=plan.read_bytes()
    _,_,_,A=templates(cl,metric,wire,3,active_only=False)
    M=formal_A3_matrix(A)
    nums,den,rows,cols=kernel_lift(M)
    chart=get_chart(cl,3)
    rad=list(combinations(range(16),2))
    source=[]
    by=[[] for _ in range(11)]
    for cell,num in enumerate(nums):
        if not num: continue
        j,k=divmod(cell,120)
        a0,b0=rad[k]
        r=TOP^((1<<a0)|(1<<b0))
        coeff=int(num)*(-1)**(a0+b0)
        for v,s,z in chart[j][1]:
            by[v].append((s,r,coeff*z))
        source.append({"chart_column":j,"omitted_radical_labels":[a0,b0],
                       "coefficient_with_orientation":coeff})
    h={}
    hraw=list(exact_raw_metric_columns(cl,metric))
    for v in range(1,11):
        for s,r,z in by[v]:
            for (e,k),c in hraw[(v-1)*32+s].items():
                value=raw_action((e,),r,0,(z,0))
                if value is None:
                    continue
                rm,m,(co,im)=value
                for q,x in enumerate((co,im)):
                    accum(h,(tuple(metric['h_component_labels'][k]),rm,m,q),c*x)
    for (_,r,m,q) in tuple(h):
        def entry(x,y):
            return h.get(((x,y),r,m,q),0)
        assert not any(entry(j,k) for j in range(2,11) for k in range(j,11))
        assert all(entry(0,j)==entry(1,j) for j in range(2,11))
        assert entry(1,1)-2*entry(0,1)+entry(0,0)==0
    g=cl['gamma_columns']
    @lru_cache(None)
    def Gamma(mask,s):
        t,c=cl['C_inverse_columns'][s]
        q,z=gamma_word(g,tuple(a for a in range(11) if mask>>a&1),t)
        return q,-c*z*(-1 if mask&1 else 1)
    matter={}
    contributions=0
    for mask,kind,k,l,v,axis,b in struct.iter_unpack("<7i",wire[12:]):
        if kind==2 or (kind==1 and axis not in (0,1)):
            continue
        for s,r,z in by[v]:
            f,fsg=Gamma(l,s)
            words=(((f,),b*fsg),) if kind==1 else (
                ((t,e,f),2*b*fsg*c) for e in range(32) for t,c in (Gamma(k,e),)
            )
            for seq,c in words:
                value=raw_action(seq,r,0,(z,0))
                if value is None:
                    continue
                rm,m,(x,y)=value
                accum(matter,(mask,rm,m,0),c*x)
                accum(matter,(mask,rm,m,1),c*y)
                contributions+=1
    m0,z=derivative(0,1)
    assert m0==0 and z==(1,0)
    assert matter=={(13,TOP,1,0):den,(14,TOP,1,0):den},matter
    faces=sorted(sum(1<<a for a in x) for x in combinations(range(11),3))
    A16=np.zeros((165,256,2),dtype=np.int64)
    for (mask,_,m,q),z in matter.items():
        assert z % den == 0
        A16[faces.index(mask),m,q]=z//den
    _,cp,_=quotient_psi(cl,faces,np.zeros((165,16,256,2),dtype=np.int64),A16)
    assert not cp.any()
    out={"schema":"11d-frozen-g31-two-radical-source-flat-A3-witness-v1",
         "strict_plan_sha256":PLAN_SHA,"solved_connected_input_block":[rows,cols],
         "literal_ordered_word_actions":contributions,
         "normalization_denominator":den,
         "input_grade":31,"source_H_boost":3,"source_radical_degree":14,
         "source_H_coefficients_Fock_state_0":source,
         "output_form_masks_radical_masks_and_Fock_states":[list(k)+[v] for k,v in sorted(matter.items())],
         "metric_is_literal_gradient":True,"ordinary_G4_and_derived_Rarita_are_zero":True}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='source_H_coefficients_Fock_state_0'})


if __name__=="__main__":
    main()
