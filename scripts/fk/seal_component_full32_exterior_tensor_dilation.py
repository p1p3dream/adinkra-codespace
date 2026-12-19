#!/usr/bin/env python3
"""Factorized global exterior-Clifford dilation and its unavoidable null-mode count."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B,D,F,S,header,sha


def toy_exterior():
    n=4
    m=1<<n
    top=m-1
    size=2*m
    ident=np.eye(size,dtype=np.int64)
    par=np.diag([(-1)**(mask.bit_count()+h) for mask in range(m) for h in (0,1)])
    kappa=np.array([[2,1,0,1],[1,3,0,0],[0,0,2,-1],[1,0,-1,4]],dtype=np.int64)
    assert np.array_equal(kappa,kappa.T)
    qweights=(1,2,-1,3)

    def wedge(mask,j):
        return (-1)**((mask&((1<<j)-1)).bit_count())

    def qold(a,t):
        b=qweights[a]
        return np.array([[0,b],[t*b,0]],dtype=np.int64)

    def geometry(t):
        ext=np.zeros((size,size),dtype=np.int64)
        kin=np.zeros_like(ext)
        old=np.diag([t*t,t])
        for v in range(m):
            w=top^v
            total=(-1)**sum(1 for i in range(n) for j in range(i) if v>>i&1 and w>>j&1)
            for h in (0,1):
                kin[2*v+h,2*w+h]=total*((-1)**(h*w.bit_count()))*old[h,h]
            for a in range(n):
                if not (v>>a&1):
                    coefficient=wedge(v,a)*((-1)**v.bit_count())
                    target=v|(1<<a)
                    ext[2*target:2*target+2,2*v:2*v+2]+=coefficient*qold(a,t)
        T=ident+ext
        I=ident.copy()
        pow_ext=ident
        for i in range(1,n+1):
            pow_ext=pow_ext@(-ext)
            I+=pow_ext
        assert np.array_equal(I@T,ident) and np.array_equal(T@I,ident)
        return T,I,kin,old

    def delta(a,t):
        out=np.zeros((size,size),dtype=np.int64)
        for v in range(m):
            for h in (0,1):
                if v>>a&1:
                    out[2*(v^(1<<a))+h,2*v+h]+=wedge(v,a)
                for j in range(n):
                    if not (v>>j&1):
                        out[2*(v|(1<<j))+h,2*v+h]+=t*kappa[a,j]*wedge(v,j)
        return out

    # Doubled old inclusion/projection keeps the check in integers.
    i2=np.zeros((size,2),dtype=np.int64)
    i2[:2]=2*np.eye(2,dtype=np.int64)
    i2[2*top:]=np.eye(2,dtype=np.int64)
    marks=0
    detected=0
    for t in range(-6,7):  # degree of the longest tested product is at most 12.
        T,I,kin,kold=geometry(t)
        Tm,Im,kinm,_=geometry(-t)
        K=Tm.T@kin@T
        Km=T.T@kinm@Tm
        assert np.array_equal(Km.T,par@K)
        P2=T[:2]+2*T[2*top:]
        for a in range(n):
            j=2*(top^(1<<a))
            P2+=2*((-1)**a)*qold(a,t)@T[j:j+2]
        # Scale factors: P2=2P, i2=2i.
        assert np.array_equal(P2@i2,4*np.eye(2,dtype=np.int64))
        assert np.array_equal(i2.T@K,kold@P2)
        assert np.array_equal(i2.T@K@i2,4*kold)
        Q=[I@delta(a,t)@T for a in range(n)]
        Qm=[Im@delta(a,-t)@Tm for a in range(n)]
        for a in range(n):
            assert np.array_equal(P2@Q[a]@i2,4*qold(a,t))
            assert not (Qm[a].T@K+par@K@Q[a]).any()
            for b in range(a,n):
                assert np.array_equal(Q[a]@Q[b]+Q[b]@Q[a],2*t*kappa[a,b]*ident)
                marks+=size**2
        if t==1:
            P2_bad=P2-T[:2]
            detected=int(np.count_nonzero(P2_bad@Q[0]@i2-4*qold(0,t)))
    assert detected
    return {"exterior_dimension":m,"polynomial_degree_bound":12,"integer_rays":13,
            "Clifford_cells":marks,"wrong_projection_detected_cells":detected}


def archive(root,boost):
    meta=json.loads(boost.read_bytes())
    labs=meta["source_sha256"]
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    tf=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    mm=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())["formats"]["H1760MJ1"]
    gp=root/mm["path"]
    assert sha(q)==labs["BF_FB6"] and sha(gp)==labs["gamma"]==mm["sha256"]
    assert sha(tf)==labs["bosonic_homotopy"]
    witt=root/"results/component_euler_action_signature_20261129/real-projective-witt-obstruction-exact.json"
    assert sha(witt)==labs["witt"]
    witt_data=json.loads(witt.read_bytes())
    assert sha(e)==witt_data["source_sha256"]["Euler"]
    kernel=root/"results/component_euler_action_signature_20261129/polynomial-kinetic-kernel-inputs-exact.json"
    assert json.loads(kernel.read_bytes())["source_sha256"]=={
        "Euler":sha(e),"real_projective_witt_inputs":sha(witt)}
    qo,qs=header(q,b"QGAUGEP1","<4IQ")
    eo,es=header(e,b"EQSUSYP1","<6IQ4i")
    assert qs[0]==es[0]==0 and qs[-1]==51667968 and es[6]==171730944
    x0,x1,y0,y1=es[7:]
    assert Fraction(y0,6*x0)==Fraction(-1,4) and Fraction(y1,6*x1)==Fraction(-1,2)
    bf=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    fb6=np.memmap(q,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))
    rawk=np.memmap(e,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    rawE=np.memmap(e,dtype="<i2",mode="r",offset=eo+rawk.nbytes,shape=(D,F,F))
    g=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    g=g.reshape(D+1,S,S).astype(np.int64)
    gamma,C=g[:D],g[-1]
    eta=np.array([-1]+[1]*(D-1),dtype=np.int64)
    lower=eta[:,None,None]*gamma

    @lru_cache(None)
    def word(axes):
        x=np.eye(S,dtype=np.int64)
        for j in axes:
            x=x@gamma[j]
        return x

    sym=list(combinations_with_replacement(range(D),2))
    a3=list(combinations(range(D),3))
    for j,inds in enumerate(sym+a3):
        expected=np.zeros((S,F),dtype=np.int64)
        if len(inds)==2:
            a,b=inds
            expected[:,S*a:S*(a+1)]+=C@lower[b]
            expected[:,S*b:S*(b+1)]+=C@lower[a]
        else:
            a,b,c=inds
            expected[:,S*c:S*(c+1)]-=C@lower[a]@lower[b]
            expected[:,S*b:S*(b+1)]+=C@lower[a]@lower[c]
            expected[:,S*a:S*(a+1)]-=C@lower[b]@lower[c]
        assert np.array_equal(expected,bf[:,j,:])
        for r in range(D):
            expected.fill(0)
            if len(inds)==2:
                for u in range(D):
                    for v in set(inds)-{r}:
                        if tuple(sorted((u,v)))==inds:
                            expected[:,S*u:S*(u+1)]-=3*word((r,v)).T
            elif r not in inds:
                w=(r,*inds)
                for u in range(D):
                    k=eta[u]*word((u,*w))
                    if u in w:
                        part=w.index(u)
                        k=k-3*((-1)**part)*word(w[:part]+w[part+1:])
                    expected[:,S*u:S*(u+1)]=k.T
            assert np.array_equal(expected,fb6[r,:,:,j]),(r,inds)
    for r in range(D):
        for i in range(D):
            for j in range(D):
                block=rawE[r,S*i:S*(i+1),S*j:S*(j+1)]
                val=C@word((i,r,j)) if len({i,r,j})==3 else np.zeros((S,S),dtype=np.int64)
                assert np.array_equal(block,val)

    # Integer exact rational-rank check on one nonzero null momentum. Timelike
    # physical forms and gauge ranks are bound by the existing quotient receipt.
    p=np.array([1,1]+[0]*(D-2),dtype=np.int64)
    assert p@np.diag(eta)@p==0
    slash_null=gamma[0]+gamma[1]
    kappa=C@slash_null
    assert np.array_equal(kappa,kappa.T)
    assert not (slash_null@slash_null).any() and not (kappa@slash_null).any()
    kappa_rank=Matrix(kappa.tolist()).to_DM().rank()
    assert kappa_rank==Matrix(slash_null.tolist()).to_DM().rank()==S//2
    assert np.array_equal(gamma[0]@gamma[0],-np.eye(S,dtype=np.int64))
    assert np.array_equal(C@gamma[0],np.eye(S,dtype=np.int64))
    kb=sum((int(p[i]*p[j])*rawk[n,:B,:B].astype(np.int64) for n,(i,j) in enumerate(sym)),
           np.zeros((B,B),dtype=np.int64))
    kf=np.einsum("i,ijk->jk",p,rawE.astype(np.int64))
    kb[66:]*=2   # use 4 K_B up to global sign
    assert np.array_equal(kb,kb.T) and np.array_equal(kf,kf.T)
    rank_b=Matrix(kb.tolist()).to_DM().rank()
    rank_f=Matrix(kf.tolist()).to_DM().rank()
    assert (rank_b,rank_f)==(47,192)
    gauges=tuple(witt_data[f"old_{parity}_quotient"]["gauge_dimension"]
                 for parity in ("bosonic","fermionic"))
    assert gauges==(56,32)  # analytic ordinary gauges have these ranks at all p!=0.
    old_modes=[B-gauges[0]-rank_b,F-gauges[1]-rank_f]
    assert old_modes==[128,128]
    return {
        "source_sha256":{"boost":sha(boost),"timelike_witt":sha(witt),
                         "polynomial_kinetic_kernel_inputs":sha(kernel),
                         "gamma":sha(gp),"BF_FB6":sha(q),"Euler":sha(e)},
        "old_B_and_all_momentum_F_literal_tensor_cells":int(bf.size+fb6.size),
        "old_E_literal_tensor_cells":int(rawE.size),
        "bound_old_action_coefficients_in_authenticated_archive":es[6],
        "exact_null_kinetic_ranks": [rank_b,rank_f],
        "exact_null_charge_rank":kappa_rank,
        "analytic_old_gauge_ranks_at_nonzero_p":gauges,
        "old_Euler_kernel_mod_gauge_at_nonzero_null":old_modes,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","boost","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    active,radical=S//2,S//2
    ext_layer=comb(radical,radical//2)
    assert ext_layer==12870 and 2**(active//2-1)*ext_layer==1647360
    z={"schema":"11d-Lorentz-exterior-tensor-dilation-null-replication-obstruction-v1",
       **archive(a.root,a.boost),"small_exact_polynomial_sign_controls":toy_exterior(),
       "raw_even_odd_each":(2**31)*(B+F),
       "generic_quotient_even_odd_each":(2**31)*(175+320),
       "nonzero_null_Euler_modes_each_after_tensor_and_shear":2**39,
       "extra_nonzero_null_Euler_modes_each":2**39-128,
       "changed_kinetic_same_exterior_quotient_null_obstruction":{
           "active_clifford_simple_dimension":2**(active//2),
           "radical_exterior_generators":radical,
           "middle_layer_dimension":ext_layer,
           "minimum_nonzero_modes_each_parity":2**(active//2-1)*ext_layer,
           "scope":"every even invariant kinetic on the inherited tensor gauge quotient, including arbitrary momentum-dependent kinetic; see proof"},
       "slash_selected_unrestricted_covariant_derivative_constraint":{
           "null_selected_charge_rank":radical,
           "null_exterior_common_kernel_or_gauge_quotient_dimension":2**active,
           "null_active_multiplicity_with_old_gauge":(2**active)*(175+320)//2**(active//2),
           "nonnull_unrestricted_source_or_gauge_quotient_dimension":0,
           "scope":"unrestricted D_(slash p zeta) constraints or gauge shifts on the whole exterior field sector; see proof"},
       "polynomial_Noether_kernel":"actual inherited gauge image, by old polynomial kernel equality and tensor product with a finite free factor",
       "scope":"globally closing Lorentz tensor dilation with exact old action pullback; rejected by factorized kinetic/gauge null replication"}
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
    print(z["old_B_and_all_momentum_F_literal_tensor_cells"],z["exact_null_kinetic_ranks"],
          z["small_exact_polynomial_sign_controls"],z["nonzero_null_Euler_modes_each_after_tensor_and_shear"],flush=True)
