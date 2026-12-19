#!/usr/bin/env python3
"""Exact low-multiplicity checks for the real 65-multiplicity Spin(10) Gram witness."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B,D,F,S,header,sha
from seal_component_full32_timelike_pair import array_parity
from seal_component_full32_spin10_branching import RHO,TARGET,ZERO,add,convolve,weight_sum


def root_and_character_controls():
    # Spin(10) spinors from the exterior model on five modes, with weights + if
    # unoccupied. Sym²V uses the symmetric-product monomial convention.
    chirals=[i for i in range(32) if i.bit_count()%2==0]
    spin_index={w:i for i,w in enumerate(chirals)}
    sw=[tuple(1-2*((w>>i)&1) for i in range(5)) for w in chirals]
    vw=[tuple((2 if j%2==0 else -2) if i==j//2 else 0 for i in range(5))
        for j in range(10)]
    sym=list(combinations_with_replacement(range(10),2))
    mp=Counter(weight_sum(tuple(vw[i] for i in h)) for h in sym)
    mp[ZERO]-=1
    form3=Counter(weight_sum(tuple(vw[i] for i in h)) for h in combinations(range(10),3))
    minus=[tuple(-x for x in w) for w in sw]
    weyl=[]
    for perm in permutations(range(5)):
        sign=(-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
        for eps in sw:
            assert prod(eps)==1
            weyl.append((tuple(RHO[i]-eps[i]*RHO[perm[i]] for i in range(5)),sign))

    def mult(c,lam):
        return sum(s*c[add(lam,w)] for w,s in weyl)

    targets=("trace16_plus","trace16_minus","traceless144_plus","traceless144_minus")
    rows=[]
    for sp in (sw,minus):
        for b in (mp,form3):
            c=convolve(Counter(sp),b)
            rows.append([mult(c,TARGET[k]) for k in targets])
    assert rows==[[0,0,0,1],[0,1,1,0],[0,0,1,0],[1,0,0,1]]
    met,thr,rsp,rsm=[],[],[],[]
    for k in range(17):
        char=Counter(weight_sum(c) for c in combinations(sw,k))
        d=convolve(char,mp)
        for label,target in [("metric54",met),("three_form120",thr),
                             ("traceless144_plus",rsp),("traceless144_minus",rsm)]:
            n=mult(d,TARGET[label])
            assert n in (0,1)
            if n:
                target.append(k)
    assert [met,thr,rsp,rsm]==[[0,4,8,12,16],[2,6,10,14],[3,7,11,15],[1,5,9,13]]

    def mode(w,i,new):
        if bool(w>>i&1)==bool(new):
            return None,0
        return w^(1<<i),(-1)**((w&((1<<i)-1)).bit_count())

    def spin_raise(r,j):
        # epsilon_(r+1) iota_r for alpha_r, iota_4 iota_3 for alpha_5.
        w=chirals[j]
        m,s=mode(w,r if r<4 else 3,0)
        if not s:
            return None,0
        n,t=mode(m,r+1 if r<4 else 4,r<4)
        return (spin_index[n],s*t) if t else (None,0)

    def vector_raise(r,j):
        if r<4:
            if j==2*(r+1):
                return 2*r,-1
            if j==2*r+1:
                return 2*(r+1)+1,1
        else:
            if j==7:
                return 8,1
            if j==9:
                return 6,-1
        return None,0

    def on_tuple(r,state,spin):
        u=defaultdict(int)
        for i,j in enumerate(state):
            k,s=(spin_raise if spin else vector_raise)(r,j)
            if not s:
                continue
            word=state[:i]+(k,)+state[i+1:]
            if spin:
                if len(set(word))!=len(word):
                    continue
                s*=(-1)**sum(x>y for h,x in enumerate(word) for y in word[h+1:])
            u[tuple(sorted(word))]+=s
        return u

    metadata={}

    def highest(degree,lam,label):
        basis=[]
        for f in combinations(range(16),degree):
            w=weight_sum(tuple(sw[j] for j in f))
            for ij in sym:
                if add(w,weight_sum(tuple(vw[k] for k in ij)))==lam:
                    basis.append((f,ij))
        equations=defaultdict(lambda:[0]*len(basis))
        for c,(f,(i,j)) in enumerate(basis):
            if i%2==0 and j==i+1:
                equations[("trace",f)][c]+=1
            for r in range(5):
                for g,s in on_tuple(r,f,True).items():
                    equations[(r,g,(i,j))][c]+=s
                for ij,s in on_tuple(r,(i,j),False).items():
                    equations[(r,f,ij)][c]+=s
        matrix=Matrix(list(equations.values()))
        kernel=matrix.nullspace()
        assert len(kernel)==1
        metadata[label]={"weight_space":len(basis),"raising_trace_rank":matrix.rank()}
        return dict(zip(basis,kernel[0]))

    h54={((),(0,0)):1}
    h120=highest(2,TARGET["three_form120"],"120_degree2")
    plus=highest(3,TARGET["traceless144_plus"],"RSplus_degree3")
    minus_rs=highest(1,TARGET["traceless144_minus"],"RSminus_degree1")

    def dot(a,b):
        return sum(Fraction(1,1 if key[1][0]==key[1][1] else 2)*u*b.get(key,0)
                   for key,u in a.items())

    def create(a,x):
        return {(tuple(sorted((x,)+f)),v):(-1)**sum(x>j for j in f)*s
                for (f,v),s in a.items() if x not in f}

    def annihilate(a,x):
        return {(tuple(j for j in f if j!=x),v):(-1)**sum(x>j for j in f)*s
                for (f,v),s in a.items() if x in f}

    x54=spin_index[(1<<0)|(1<<4)]
    x120create=spin_index[(1<<1)|(1<<2)]
    x120ann=spin_index[(1<<0)|(1<<3)]
    p=dot(minus_rs,create(h54,x54))
    q=dot(minus_rs,annihilate(h120,x120ann))
    r=dot(plus,create(h120,x120create))
    norms=(dot(h120,h120),dot(minus_rs,minus_rs),dot(plus,plus))
    assert (p,q,r)==(1,3,10) and norms==(Fraction(63,5),3,Fraction(70,3))
    # Unit old A120 has positive-branch norm²=7/5. The conjugate
    # degree pair splits by 1/sqrt(2), cancelled by the unit complex
    # charge Clifford map sqrt(2) times creation or contraction.
    coef=[p*p/norms[1],Fraction(7,5)*q*q/(norms[0]*norms[1]),
          Fraction(7,5)*r*r/(norms[0]*norms[2])]
    assert coef==[Fraction(1,3),Fraction(1,3),Fraction(10,21)]
    # The real structure is antilinear complement of occupation, with
    # (-1)^sum(occupied zero-based mode indices), not plain complement.
    state=np.arange(2**16,dtype=np.uint32)
    comp=state^((1<<16)-1)
    reality=1-2*array_parity(state&np.uint32(0xaaaa)).astype(np.int8)
    assert np.all(reality*reality[comp]==1)
    for j in range(16):
        sign=1-2*array_parity(state&np.uint32((1<<j)-1)).astype(np.int8)
        # Compare R epsilon_j with iota_j R, and vice versa.
        assert np.array_equal(reality[state^(1<<j)]*sign,reality*sign[comp])
    return {
        "cross_Hom_order":"trace+ trace- RS+ RS-; rows S+54 S+120 S-54 S-120",
        "cross_Hom_multiplicities":rows,"positive_W54_old_type_degrees":[met,thr,rsp,rsm],
        "highest_weight_root_checks":metadata,
        "unnormalized_highest_pairings_metric_overlap_separate":[int(p),int(q),int(r)],
        "highest_norms_120_RSminus_RSplus":[str(x) for x in norms],
        "squared_unit_positive_rows_metric_overlap_separate":[str(x) for x in coef],
        "squared_positive_RS_embedding_norm":6,"squared_negative_RS_embedding_norm":5,
        "Fock_real_structure":"antilinear occupation complement, sign (-1)^sum(zero-based occupied modes)",
        "Fock_real_structure_mode_state_cells":16*(2**16),
    }


def old_checks(root,witt,branching):
    w=json.loads(witt.read_bytes())
    s=json.loads(branching.read_bytes())
    labels=w["source_sha256"]
    assert s["input_sha256"]["witt"]==sha(witt)
    negative=s["old_type_multiplicities_unreversed_even_odd"]["vector10"]
    assert negative["traceless144_plus"]==negative["traceless144_minus"]==[0,2]
    mm=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())["formats"]["H1760MJ1"]
    gp=root/mm["path"]
    qp=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    ep=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    assert sha(gp)==mm["sha256"]==s["input_sha256"]["gamma"]
    assert sha(qp)==labels["six_FB_and_BF"] and sha(ep)==labels["Euler"]
    qo,_=header(qp,b"QGAUGEP1","<4IQ")
    eo,_=header(ep,b"EQSUSYP1","<6IQ4i")
    BF=np.memmap(qp,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    FB6=np.memmap(qp,dtype="<i4",mode="r",offset=qo+BF.nbytes,shape=(D,S,F,B))[0]
    e0=np.memmap(ep,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    ef=np.memmap(ep,dtype="<i2",mode="r",offset=eo+e0.nbytes,shape=(D,F,F))[0,S:,S:].astype(np.int64)
    pin=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    pin=pin.reshape(D+1,S,S).astype(np.int64)
    gamma,C=pin[:D],pin[-1]
    eta=np.array([-1]+[1]*(D-1))
    lower=eta[:,None,None]*gamma
    ident=np.eye(S,dtype=np.int64)
    zero=np.zeros_like(ident)
    assert np.array_equal(C,-gamma[0])
    assert np.array_equal(gamma[1:],gamma[1:].transpose(0,2,1))
    assert np.array_equal(gamma[0],-gamma[0].T)
    rotation_cells=0
    for i,j in combinations(range(1,D),2):
        spinmat=gamma[i]@gamma[j]
        assert np.array_equal(spinmat.T,-spinmat) and not (spinmat.T@C+C@spinmat).any()
        for k in range(D):
            target=2*gamma[i] if k==j else -2*gamma[j] if k==i else zero
            assert np.array_equal(spinmat@gamma[k]-gamma[k]@spinmat,target)
            rotation_cells+=S*S

    def gamma_word(word):
        result=ident
        for j in word:
            result=result@gamma[j]
        return result

    spaces=list(combinations_with_replacement(range(D),2))+list(combinations(range(D),3))
    for r,ws in enumerate(spaces):
        b=np.zeros((S,F),dtype=np.int64)
        f=np.zeros_like(b)
        if len(ws)==2:
            i,j=ws
            b[:,S*i:S*(i+1)]+=C@lower[j]
            b[:,S*j:S*(j+1)]+=C@lower[i]
            for u in range(D):
                for v in range(1,D):
                    if tuple(sorted((u,v)))==ws:
                        f[:,S*u:S*(u+1)]+=(-3*gamma_word((0,v))).T
        else:
            i,j,k=ws
            b[:,S*k:S*(k+1)]-=C@lower[i]@lower[j]
            b[:,S*j:S*(j+1)]+=C@lower[i]@lower[k]
            b[:,S*i:S*(i+1)]-=C@lower[j]@lower[k]
            if 0 not in ws:
                quad=(0,*ws)
                for u in range(D):
                    val=eta[u]*gamma_word((u,*quad))
                    if u in quad:
                        ix=quad.index(u)
                        val+=(-3)*((-1)**ix)*gamma_word(quad[:ix]+quad[ix+1:])
                    f[:,S*u:S*(u+1)]=val.T
        assert np.array_equal(b,BF[:,r,:]) and np.array_equal(f,FB6[:,:,r]),ws

    keep=[j for j,ax in enumerate(spaces) if 0 not in ax]
    kb4=-e0[0][np.ix_(keep,keep)].astype(np.int64)
    kb4[55:]*=2
    trace=np.array([int(len(spaces[j])==2 and spaces[j][0]==spaces[j][1]) for j in keep[:55]])
    expected=np.diag(np.r_[2-trace,2*np.ones(120,dtype=np.int64)])
    expected[:55,:55]-=np.outer(trace,trace)
    assert np.array_equal(kb4,expected)
    Y=gamma[1:].reshape(320,S)
    assert np.array_equal(ef,np.eye(320,dtype=np.int64)-Y@Y.T)

    # Exact Gaussian-integer evaluation of highest physical input coordinates.
    # Coefficients stay well below 2**53. Norms are recovered as integers.
    metric=np.zeros(B,dtype=np.complex128)
    three=np.zeros_like(metric)
    for k,key in enumerate(spaces):
        if len(key)==2 and min(key)>=1 and max(key)<=2:
            metric[k]=1j**key.count(2)
        if len(key)==3 and 0 not in key and [(c-1)//2 for c in key]==[0,1,2]:
            three[k]=1j**sum(c in (2,4,6) for c in key)

    def norm(x):
        assert np.max(np.abs(x))<2**20
        assert np.array_equal(x.real,np.rint(x.real)) and np.array_equal(x.imag,np.rint(x.imag))
        a,b=x.real.astype(np.int64),x.imag.astype(np.int64)
        return int(a@a+b@b)

    magnitudes=[]
    for h,wgt,h_norm in [(metric,(-1,1,1,1,-1),1),(three,(1,-1,-1,1,1),4),
                         (three,(1,-1,-1,1,-1),4)]:
        h_keep=h[keep]
        assert h_keep.conjugate()@kb4@h_keep==4*h_norm
        project=np.eye(S,dtype=np.complex128)
        for j,z in enumerate(wgt):
            project=(ident-1j*z*(gamma[2*j+1]@gamma[2*j+2]))@project
        col=int(np.flatnonzero(np.any(project,axis=0))[0])
        q=project[:,col]
        for j,z in enumerate(wgt):
            assert np.array_equal((gamma[2*j+1]@gamma[2*j+2])@q,1j*z*q)
        val=np.einsum("a,arb,b->r",q,FB6[:,S:,:],h)
        assert not (Y.T@val).any()
        magnitudes.append(str(Fraction(norm(val),36*norm(q)*h_norm)))
    assert magnitudes==["2","2","2"]
    assert s["W65_negative_scalar_and_vector_branch_three_form_pullback"]["W54_signed_Gram_multiplier"]=="7/10"
    return {
        "input_sha256":{"witt":sha(witt),"branching":sha(branching),"gamma":mm["sha256"],
                        "Euler":labels["Euler"],"BF_FB6":labels["six_FB_and_BF"]},
        "raw_timelike_old_B_and_F_covariant_tensor_cells":int(BF.size+FB6.size),
        "old_positive_spatial_formula_cells":int(kb4.size+ef.size),
        "old_gamma_compact_rotation_generator_cells":rotation_cells,
        "physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate":magnitudes,
        "negative_vector_RS_multiplicities_by_chirality":[2,2],
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","witt","branching","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z={"schema":"11d-full32-Spin10-W65-uniform-old-Gram-witness-v1",
       **root_and_character_controls(),**old_checks(a.root,a.witt,a.branching),
       "real_multiplicity":65,"generic_line_even_odd":[32768*65]*2,
       "scope":"Spin(10)-equivariant uniform timelike-line old Gram witness; no eleven-variable or nonzero-null lift"}
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
    print(z["highest_weight_root_checks"],z["squared_unit_positive_rows_metric_overlap_separate"],
          z["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"],flush=True)
