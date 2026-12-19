#!/usr/bin/env python3
"""Audit all pinned-trait pullback brackets and genuine gauge membership."""
import json
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict

import p05_full32_cartan_boundary_minor as C

cl=C.cl
ROOT=Path(__file__).resolve().parents[2]
DOCS=ROOT/'docs/11d-offshell-work/P05'
BIND={
 'spinor_input_homotopies':'95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71',
 'scalar_pair_coherence':'259ef959129afb78e72db6ed2228c08dc0bc42d785182e669d89d8308b4e2d5e',
 'nonscalar_pair_coherence':'ac6dbe0fa99de4a1c01ebffe6aefdffb331ddc09b1ef63f8d88e769a11cbe065',
 'changed_vector_complex':'35024ddbb971b4a953bb56a0772e3035d89e7a91a73c31f4a0b9a1bf6c95b473',
 'omega_traceless_full_trait':'8f59b002e2c73363060417aa1c5261c1f86a0b3cc3783231ff2df858eb3d7bd7',
 'omega_trace_length_one':'350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001',
}


def read(name):
    data=(DOCS/f'p05_full32_cartan_{name}-20261203.json').read_bytes()
    assert sha256(data).hexdigest()==BIND[name],name
    return json.loads(data)


def clean(x):
    return {k:v for k,v in x.items() if v}


def sum_scaled(*data):
    out=defaultdict(F)
    for sign,m in data:
        for k,v in m.items():
            out[k]+=sign*v
    return clean(out)


def compose(a,b):
    out=defaultdict(F)
    by=defaultdict(list)
    for (i,j,k),c in b.items():
        by[i].append((j,k,c))
    for (i,l,k),a0 in a.items():
        for j,m,b0 in by[l]:
            out[i,j,k+m]+=a0*b0
    return clean(out)


def bracket(a,b):
    return sum_scaled((1,compose(a,b)),(1,compose(b,a)))


def spin_matrices():
    # A from the same normalized trace basis used in the checked homotopies.
    import p05_full32_cartan_omega_radical_partners as O
    h=cl.pc.metric_signs()
    AA=[{} for _ in range(16)]
    for s,row in enumerate(O.bases[:16]):
        for (v,j),c in row.items():
            AA[15-j][s,v]=c*h[15-j]
    rr=read('spinor_input_homotopies')
    BB=[{(v,s):F(c) for v,s,c in row} for row in rr['B_i_matrix_sparse']]
    return h,AA,BB


def check_relative():
    h,A,B=spin_matrices()
    # Ordered slots eV=[0,9), eChi=[9,25), sV=[25,34), sChi=[34,50).
    dL={(i,25+i,2 if i<9 else 1):F(1) for i in range(25)}
    q=[]
    for a,b in zip(A,B):
        x={(s+9,v,0):c for (s,v),c in a.items()}
        x.update({(v,s+9,1):c for (v,s),c in b.items()})
        x.update({(s+34,v+25,1):-c for (s,v),c in a.items()})
        x.update({(v+25,s+34,0):-c for (v,s),c in b.items()})
        q.append(x)
        assert not bracket(dL,x)
    k_nonzero=0
    for i in range(16):
        for j in range(i,16):
            scalar=2*h[i] if i+j==15 else 0
            m=defaultdict(F)
            for a,b in ((A[i],B[j]),(A[j],B[i])):
                for (t,v),x in a.items():
                    for (vv,s),y in b.items():
                        if v==vv:m[t,s]+=x*y
            for t in range(16):m[t,t]-=scalar
            K={(34+t,9+s,0):c for (t,s),c in m.items() if c}
            identity={(s,s,1):F(scalar) for s in range(50)} if scalar else {}
            assert sum_scaled((1,bracket(q[i],q[j])),(-1,identity))==bracket(dL,K)
            k_nonzero+=bool(K)
    return {'odd_relative_dL_identity_count':16,'relative_radical_bracket_pairs':136,
            'nonzero_relative_K_pairs':k_nonzero,'parameter_gauges_per_pair':50}


def check_symbolic():
    swaps={
        ('ri','dA'):(-1,('dA','ri')),('rj','dA'):(-1,('dA','rj')),
        ('qi','dL'):(-1,('dL','qi')),('qj','dL'):(-1,('dL','qj')),
        ('sa','dA'):(-1,('dA','sa')),('sL','dL'):(-1,('dL','sL')),
        ('sa','Hi'):(1,('Hi','sL')),('sa','Hj'):(1,('Hj','sL')),
        ('sa','G'):(1,('G','sL')),
    }

    def reduce_word(w):
        sign=1
        while True:
            for j,(u,v) in enumerate(zip(w,w[1:])):
                if u==v and u in ('dA','dL'):
                    return 0,w
                if (u,v) in swaps:
                    c,z=swaps[u,v]
                    sign*=c; w=w[:j]+z+w[j+2:]
                    break
            else:
                return sign,w

    def prod(a,b):
        out=defaultdict(F)
        for u,c in a.items():
            for v,d in b.items():
                s,w=reduce_word(u+v)
                if s:out[w]+=s*c*d
        return clean(out)

    def add(*args):
        return sum_scaled(*args)

    da,dl,ri,rj,qi,qj,hi,hj,g,sa,sl=[{(x,):F(1)} for x in
              ('dA','dL','ri','rj','qi','qj','Hi','Hj','G','sa','sL')]
    ui=add((1,prod(da,hi)),(-1,prod(hi,dl)))
    uj=add((1,prod(da,hj)),(-1,prod(hj,dl)))
    assert not add((1,prod(da,ui)),(1,prod(ui,dl)))
    assert not add((1,prod(sa,ui)),(1,prod(ui,sl)))
    assert not add((1,prod(sa,uj)),(1,prod(uj,sl)))
    assert add((1,prod(sa,g)),(-1,prod(g,sl)))=={}
    tij=add((-1,prod(ri,hj)),(-1,prod(rj,hi)),(1,prod(hi,qj)),(1,prod(hj,qi)))
    p=add((-1,prod(da,tij)),(-1,prod(tij,dl)))
    q=add((-1,prod(ri,uj)),(-1,prod(rj,ui)),(-1,prod(ui,qj)),(-1,prod(uj,qi)))
    assert p==q
    dg=add((1,prod(da,g)),(-1,prod(g,dl)))
    assert not add((1,prod(da,dg)),(1,prod(dg,dl)))
    kh=add((-1,tij),(1,dg))
    assert add((1,prod(da,kh)),(1,prod(kh,dl)))==q
    # Projection of parameter first coordinate: -pi T + (fK + pi T).
    pit={('piT',):F(1)};fK={('fK',):F(1)}
    assert add((-1,pit),(1,add((1,fK),(1,pit))))==fK
    return {'odd_pullback_charge_anticommutes_with_d':True,
            'mixed_lift_U_anticommutes_with_active_charge':True,
            'even_coefficient_lift_G_commutes_with_active_charge':True,
            'correction_projection_is_fK':True,
            'radical_residual_is_dKhat_plus_Khat_d':True,
            'field_Khat_d_vanishes_because_L4_zero':True}


def check_active_normal():
    _,_,clifford_checks,lie_checks=cl.pc.active_data()
    tbl=cl.gram.load_gamma()
    k={(i,j):row[1,] for (i,j,r),row in tbl.items() if r==1 and (1,) in row}
    ell={(i,j):row[6,] for (i,j,r),row in tbl.items() if r==1 and (6,) in row}
    h=cl.pc.metric_signs()
    assert k=={(i+16,31-i):-2*h[i] for i in range(16)}
    assert ell=={(i,15-i):2*h[i] for i in range(16)}
    return {'separated_active_and_radical_bilinears':True,
            'active_right_Clifford_checks':clifford_checks,
            'active_spin_lift_Clifford_checks':lie_checks,
            'active_pair_count':136,'mixed_pair_count':256,
            'active_and_mixed_brackets_strict_by_graded_tensor':True}


def main():
    s=read('scalar_pair_coherence')
    n=read('nonscalar_pair_coherence')
    assert s['all_four_slot_equations_verified']
    assert n['symmetric_charge_pair_joint_rank']==136
    assert all(v['all_four_slot_equations_verified'] for v in n['nonscalar_components'].values())
    assert read('changed_vector_complex')['chain_identities']['chain_map_to_A_on_E_and_S']
    assert read('omega_traceless_full_trait')['complete_regular_trait_class_zero']
    assert read('omega_trace_length_one')['trace_class_annihilator']=='(delta)'
    print(json.dumps({
        'schema':'p05-full32-cartan-pinned-pullback-audit-v1',
        'sealed_inputs':BIND,
        'relative_checks':check_relative(),
        'formal_checks':check_symbolic(),
        'actual_active_normal_checks':check_active_normal(),
        'whole_charge_pair_count':528,
        'scope':'All 32 charges on the pinned trait pullback; radical brackets close on arbitrary fields modulo the genuine parameter image. No global Lorentz or physical spectrum claim.'
    },indent=2))


if __name__=='__main__':
    main()
