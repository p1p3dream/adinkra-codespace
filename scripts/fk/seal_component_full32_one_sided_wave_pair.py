#!/usr/bin/env python3
"""One-sided normal lattice with an exact propagating paired simple."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import I, Matrix, Symbol, diag, eye, simplify, zeros

from seal_component_euler_action_signature import sha


def tidy(m):
    return m.applyfunc(simplify)


def control():
    n=4
    N=1<<n
    s=Symbol("s")
    flip=diag(*((-1)**m.bit_count() for m in range(N)))
    ins=[zeros(N) for _ in range(n)]
    create=[zeros(N) for _ in range(n)]
    B=zeros(N)
    for m in range(N):
        for a in range(n):
            b=1<<a
            e=(-1)**(m&(b-1)).bit_count()
            (ins if m&b else create)[a][m^b,m]=e
        c=m^(N-1)
        B[m,c]=(-1)**sum(i>j for i in range(n) if m&(1<<i) for j in range(n) if c&(1<<j))
    J=diag(*([1]*(N-1)),s)
    Qp=[tidy(J.inv()*(i+s*c)*J) for i,c in zip(ins,create)]
    Qm=[i-s*c for i,c in zip(ins,create)]
    K=B*J
    Km=flip*K.T
    for a in range(n):
        assert all(s not in e.as_numer_denom()[1].free_symbols for e in Qp[a])
        assert tidy((ins[a]+s*create[a])*J-J*Qp[a])==zeros(N)
        assert tidy(Qm[a].T*K+flip*K*Qp[a])==zeros(N)
        assert tidy(Qp[a].T*Km+flip*Km*Qm[a])==zeros(N)
        for b in range(n):
            assert tidy(Qp[a]*Qp[b]+Qp[b]*Qp[a])==2*int(a==b)*s*eye(N)
            assert tidy(Qm[a]*Qm[b]+Qm[b]*Qm[a])==-2*int(a==b)*s*eye(N)
    assert simplify(K.det()/s) in (-1,1)
    nullK=K.subs(s,0)
    l,r=nullK.T.nullspace(),nullK.nullspace()
    assert len(l)==len(r)==1
    assert l[0]==eye(N)[:,0] and r[0]==eye(N)[:,N-1]
    assert l[0].T*K.diff(s).subs(s,0)*r[0]==Matrix([[1]])
    directional=[]
    for label,u in (("nonisotropic",(1,0,0,0)),("isotropic",(1,I,0,0))):
        h=[]
        for Q in (Qp,Qm):
            D=sum((u[i]*Q[i].subs(s,0) for i in range(n)),zeros(N))
            assert D*D==zeros(N)
            h.append(N-2*D.rank())
        directional.append([label,*h])
    assert directional==[["nonisotropic",0,0],["isotropic",2,0]]
    return {"radical_generators":n,"one_simple_determinant_order":1,
            "kernel_lines_left_degree_right_degree":[0,n],
            "normal_crossing_rank":1,"both_Ward_identities":True,
            "directional_fibre_homology_plus_minus":directional}


def seal(flat, hidden, torsion):
    f,h,t=(json.loads(p.read_bytes()) for p in (flat,hidden,torsion))
    assert f["ordinary_regular_old_readout_torsion_case_excluded"]
    assert t["source_sha256"]["flat_gate"]==sha(flat)
    assert t["normal_wave_crossing_rank_each_parity"]==0
    assert t["old_normal_crossing_rank_each_parity"]==128
    return {
        "schema":"11d-one-sided-flat-normal-wave-pair-boundary-control-v1",
        "source_sha256":{k:sha(p) for k,p in (("flat",flat),("hidden_pole",hidden),("buried_torsion",torsion))},
        "radical_generators":16,"gauge_rank_drop":0,
        "regular_field_rank_each_restored_parity":128*2**16,
        "left_and_right_splittings":{"plus":"top-weighted", "minus":"regular"},
        "null_Euler_and_wave_crossing_each_restored_parity":[128,128],
        "null_socle_top_reduced":{"plus":[2,16],"minus":[1,1]},
        "line_quotient_socle_top_reduced":{"plus":[1,16],"minus":[16,1]},
        "directional_quadric_generic_rank_plus_minus":[1,0],
        "compact_exact_control":control(),
        "scope":"independent regular local opposite normal charts, no gauge or torsion; correct one-simple wave count but violates genuine opposite Lorentz transport; no old-action embedding"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("flat","hidden","torsion","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.flat,a.hidden,a.torsion)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
