#!/usr/bin/env python3
"""Bind the pinned even sign and the genuine residual quadratic Casimir."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from time import monotonic
import json
import struct

import numpy as np
import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import p05_full32_cartan_regular_lorentz_operator_gate as old

H=old.h
P=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
FILTER='87a981f2f6d2d5afefff87d328d2fa48b44e8d1435c11bcfc65feb30ac07eaf4'
EIGEN='44932b866050bc50f7215d59e7e4d6bab1643065db5d06f256d8b1e914d821e2'
WAVE='c239d3dafbcd54571073d8b4c449fe1457f32d1493b84e954644f0aba3a0ddc2'
CAP=15_000_000

def hash_check(name,h):
    b=(P/name).read_bytes()
    assert sha256(b).hexdigest()==h
    return json.loads(b)

def put(z,k,v):
    a=z.get(k,0)+v
    if a:
        z[k]=a
    else:
        z.pop(k,None)

def pfaff(mat):
    # Small pivoted exact Pfaffian; no floating square root.
    a=[list(map(F,row)) for row in mat]
    n=len(a)
    z=F(1)
    for i in range(0,n,2):
        j=next(j for j in range(i+1,n) if a[i][j])
        if j!=i+1:
            a[j],a[i+1]=a[i+1],a[j]
            for row in a:
                row[j],row[i+1]=row[i+1],row[j]
            z=-z
        f=a[i][i+1]
        z*=f
        for u in range(i+2,n):
            for v in range(u+1,n):
                a[u][v]-=(a[i][u]*a[i+1][v]-a[i][v]*a[i+1][u])/f
                a[v][u]=-a[u][v]
    return z

def matrix():
    blob=gram.GAMMA.read_bytes()
    assert sha256(blob).hexdigest()==gram.GAMMA_SHA
    g=(2*np.array(struct.unpack_from('<11264h',blob,72),dtype=np.int64)).reshape(11,32,32)
    frames=[g[0]//2,*[(g[i]+sg*g[i+5])//2 for i in range(2,6) for sg in (1,-1)]]
    eta=[1,1,-1,1,-1,1,-1,1,-1]
    n=[g[1],g[6]]  # n=k+2delta*ell, with ell=word 6 / 2.
    p=[n[0],-n[1]]
    eye=np.eye(32,dtype=np.int64)
    for i,j in product(range(9),repeat=2):
        assert np.array_equal(frames[i]@frames[j]+frames[j]@frames[i],2*eta[i]*eye*(i==j))
    for a in frames:
        for b in n:
            assert not (a@b+b@a).any()
    assert not (n[0]@n[0]).any() and not (n[1]@n[1]).any()
    assert np.array_equal(n[0]@n[1]+n[1]@n[0],4*eye)

    h=np.zeros((16,16),dtype=np.int64)
    for i in range(16):
        h[i,15-i]=-H[i]
    metric=[np.zeros((32,32),dtype=np.int64) for _ in range(2)]
    metric[0][16:,16:]=h
    metric[1][:16,:16]=h
    j0=frames[0]@frames[1]
    assert np.array_equal(j0@j0,-eye)
    skew=j0[:16,:16]@h  # h^{-1}=h in each constant block.
    assert np.array_equal(j0[16:,16:],j0[:16,:16])
    assert not j0[:16,16:].any() and not j0[16:,:16].any()
    assert np.array_equal(skew.T,-skew)
    pp=pfaff(skew.tolist())
    assert pp in (-1,1)

    gens=[]
    for a,b in combinations(range(10),2):
        spin=[x@frames[a] for x in (n if b==9 else [frames[b]])]
        # Each integer stored here is twice the physical label action.
        for k in range(len(spin)+1):
            gsym=sum((x.T@u+u@x for j,x in enumerate(spin)
                      for s,u in enumerate(metric) if j+s==k),np.zeros_like(eye))
            assert not gsym.any(),(a,b,k)
            slash=sum((x@y-y@x for j,x in enumerate(spin)
                       for s,y in enumerate(p) if j+s==k),np.zeros_like(eye))
            assert not slash.any(),(a,b,k)
        terms={}
        # Right spin lift 1/4 sum R(Ae_i) R(g_R-dual e_i),
        # including 1/2 for each stored spin generator.
        for k,M in enumerate(spin):
            for v,i in zip(*np.nonzero(M)):
                v,i=int(v),int(i)
                j=16*(i//16)+15-(i%16)
                m=k-int(i<16)
                if v<j:
                    put(terms,(m,v,j),-F(int(M[v,i])*H[i%16],8))
                elif j<v:
                    put(terms,(m,j,v),F(int(M[v,i])*H[i%16],8))
                else:
                    # trace-free lift, no R_i^2 term survives on the split pairs
                    assert j%16+v%16!=15
        vals=[]
        for k,M in enumerate(spin):
            vals.extend((k,int(i),int(j),F(int(M[i,j]),2)) for i,j in zip(*np.nonzero(M)))
        # Test [R(A), R(e_t)]=R(Ae_t) in the right sign convention.
        check={}
        for (k,i,j),x in terms.items():
            u=16*(j//16)+15-j%16
            w=16*(i//16)+15-i%16
            put(check,(k+int(j<16),i,u),-2*H[j%16]*x)
            put(check,(k+int(i<16),j,w),2*H[i%16]*x)
        assert check=={(k,i,j):x for k,i,j,x in vals},(a,b)
        if b==9:
            assert all(k>=0 for k,i,j in terms)
        gens.append((a,b,vals,terms,eta[a]*(4 if b==9 else eta[b])))
    return gens,pp

def r_pre(i,u,m):
    # R_i^t on the literal sparse (right-active Fock, dual radical exterior) basis.
    if i>=16:
        v=u^(1<<min(i-16,31-i))
        a=old.cl.pc.g(i-16,v).get(u,0)
        if a:
            yield 0,v,m,a
    else:
        j=15-i
        sign=(-1)**u.bit_count()
        if m>>i&1:
            yield 0,u,m^(1<<i),sign*(-1)**(m&((1<<i)-1)).bit_count()
        if not (m>>j)&1:
            yield 1,u,m^(1<<j),-H[i]*sign*(-1)**(m&((1<<j)-1)).bit_count()

def a_pre(s,lam,u,m):
    a,b,vals,terms,gn=s
    for j,i in enumerate(lam):
        for k,ii,l,x in vals:
            if l==i:
                putv=tuple(sorted((*lam[:j],ii,*lam[j+1:])))
                # Derivative multiplicity belongs to the predecessor.
                n=lam.count(ii)+1 if ii!=i else lam.count(i)
                if lam.index(i)==j:
                    yield (k,putv,u,m),-n*x
    for (r,i,j),n in terms.items():
        for s0,v,x,c in r_pre(i,u,m):
            for s1,z,y,d in r_pre(j,v,x):
                yield (r+s0+s1,lam,z,y),n*c*d

def price(gens):
    # A single bounded Krylov row (4C2-85). Restrict to the weight-zero
    # bidegree-(2,2) block of the archived true gravitational point.
    # This linear functional vanishes on the vector relations.
    pt=(0,7,24,31)
    u=1
    m=65431
    w=old.cl.sum_weight(tuple(i for i in range(16) if m>>i&1))
    wu=tuple(-old.cl.pc.spinlift(a,u).get(u,0) for a in old.cl.pc.label_maps()[8:])
    assert w==wu and m.bit_count()==13 and u.bit_count()==1
    slots=[v for v in combinations_with_replacement(pt,4) if sum(i<16 for i in v)==2
           and old.cl.sum_weight(v)==(0,0,0,0)]
    assert (0,7,24,31) in slots
    out={(0,k,u,m):F(72-85) for k in slots}
    work=0
    split=[]
    for a,b,vals,terms,n in gens:
        if b!=9:
            continue
        key=(a,b,vals,terms,n)
        first={}
        for k in slots:
            for j,c in a_pre(key,k,u,m):
                work+=1
                put(first,j,c)
        duo={}
        for (p,L,x,z),c in first.items():
            for (q,K,v,mm),d in a_pre(key,L,x,z):
                work+=1
                assert work<CAP
                put(duo,(p+q-1,K,v,mm),-4*c*d/n)
        for k,x in duo.items():
            put(out,k,x)
        split.append((a,len(first),len(duo)))
    dg=Counter(k[0] for k in out)
    # A regular input y has no negative coefficients. The constant row
    # needs precisely the listed valuation-zero and valuation-one reads.
    needed={(-k[0],*k[1:]):x for k,x in out.items() if k[0]<=0}
    ncnt=Counter(k[0] for k in needed)
    read=lambda rows:[(k,str(c)) for k,c in sorted(rows.items())]
    return dict(site=dict(gravitational_point=pt,radical_lambda_degree=2,
                         compact_weight_zero=True,right_active_mask=u,dual_radical_mask=m,
                         raw_source_monomials=slots),krylov_root=85,
                transposed_site_terms=len(out),support_by_delta_shift=sorted(dg.items()),
                intermediate_rows=split,nonzero_transition_charges=work,work_cap=CAP,
                constant_output_needed_input_counts=sorted(ncnt.items()),
                first_required_input=read(needed)[0],
                normalized_4C2_minus_85_transpose_hash=sha256(json.dumps(read(out)).encode()).hexdigest(),
                constant_output_literal_stencil=read(needed))

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    f=hash_check('p05_full32_cartan_plus_factor_filter-20261204.json',FILTER)
    hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',EIGEN)
    assert hash_check('p05_full32_cartan_pinned_wave_membership_audit-20261204.json',WAVE)['no_pole_coefficients_used']
    use=[j for v in f['parity_packets'] if v['fock_parity']==0
         for j in v['isotypes'] if j['wave_restrictions']]
    by={}
    for q in use:
        by.setdefault(q['four_times_casimir'],[]).append(q['doubled_highest'])
    assert sorted(by)==[85,117,133,165,189,221,253,285,357]
    assert all(len(v)==2 and v[0][:4]==v[1][:4] and v[0][4]==-v[1][4] for v in by.values())
    gates,pp=matrix()
    control=price(gates)
    result=dict(schema='p05-cartan-pinned-even-quadratic-operator-v1',
                orientation='right central -1 = B/delta^8 in the archived plus convention',
                compact_rotation_plane=['word 0/2','(word 2+word 7)/2'],
                constant_radical_pfaffian=str(pp),constant_active_pfaffian=str(pp),
                full_pfaffian='delta^-8',symboled_generators=len(gates),
                each_fixes_slash_and_skew_clifford_and_right_lift_commutator=True,
                operator_term_hash=sha256(json.dumps([(a,b,[(k,i,j,str(x)) for k,i,j,x in vals],
                    [(k,str(c)) for k,c in sorted(sp.items())],n) for a,b,vals,sp,n in gates]).encode()).hexdigest(),
                q='-4 delta',noncompact_normal_norm='4 delta',
                exact_four_times_casimir_bins=by,central_filter_degree=8,
                retained_eigenlift_receipt=EIGEN,retained_wave_receipt=WAVE,
                operator_preflight=control,
                missing_input='degree-four actual divided-normal coefficient functional through order one on the transposed site',
                no_physical_evaluation=True,elapsed_seconds=monotonic()-t)
    a.out.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
