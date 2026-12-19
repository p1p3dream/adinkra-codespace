"""Replay the existing common correction, then jointly extend it to (3,3)."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_gram import EDGES, TDIM, entries, kron
from p05_doublet_carrier_spin4_complement_rank4 import (
    TYPES, flatten, literal_certificate, make_trace, map_rows, new_bases, obj_m)
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import progress
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_gauge_spin32 import Data, eye, simp
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_doublet_uncontracted_euler_first_bracket import adj, old
from p05_six_silent_one_form_exact import dm

JOINT=TYPES+((2,2),)


def eid(t):
    return f'{t[0]+1},{t[1]+1}'


def lift_actual(raw):
    d=raw[0].domain
    from p05_doublet_carrier_spin4_complement_rank4 import I4
    cc=[a.to_dok() for a in raw]
    cells={}
    for i,e in enumerate(EDGES):
        for j,f in enumerate(EDGES):
            w=e+f
            if len(set(w))!=4:continue
            sign=(-1)**sum(a>b for a in e for b in f)
            k=I4[tuple(sorted(w))]
            for (a,b),x in cc[k].items():cells[32*i+a,32*j+b]=x*sign
    M=obj_m(896,896,cells,d)
    assert M==da(M)
    return M


def replay(raw,oldm,left,right):
    matrix=lift_actual(raw)
    corrected={};report=[]
    for t,n in sorted(TDIM.items()):
        s=left.get(t)
        nr=0 if t not in right else right[t].shape[1]
        G=dm(array(dict(shape=(n,n),entries=oldm[eid(t)])))
        if s is not None:
            r=s.shape[1]
            assert r+nr==n
            J=da(s)*matrix*s
            C=J.hstack(zeros(r,nr)).vstack(zeros(nr,n))
            G=G+C
        else:assert nr==n
        corrected[t]=G
        j=inertia(G)
        report.append(dict(type=list(map(int,eid(t).split(','))),copies=n,rank=n-j['inertia'][2],
                           inertia=j['inertia'],pivot_chain_sha256=j['pivot_chain_sha256']))
    return corrected,report


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    first,hfirst=read('p05_doublet_carrier_spin4_complement_gram-20261202.json',
                      '1178ef0843a5e29027cb0162a558dcd7af4fa9974156dc37a66a374074d57af4')
    hom,h=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json',
                 '07d8ce782cb3e093bbf27dab7f19b888c85ebea205a02ec523f583bca4e34401')
    m0,_=read('p05_doublet_carrier_spin4_complement_gram_matrix-20261202.json',first['witness_matrix_sha256'])
    mh,_=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',hom['witness_matrix_sha256'])
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',first['quotient_sha256'])
    pi=array(z['shaped_arrays']['quotient_pi']);pid=dm(pi)
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    _,kp,_,_=form_euler(d)
    U=simp(kp[0,0]*B[14:,12:]);E=dm(pi*kron(dm(eye(8)),dm(U)).to_Matrix())
    L=pid*kron(dm(eye(8)),dm(adj(d.A)*d.A))*da(pid)*da(E).nullspace(divide_last=True).transpose()
    labels,C,(S4i,m4),r,ql,qr,physical,left,right=new_bases(d,B,F,pi,E,U,L,types=JOINT,full=True)
    assert (2,2) not in right and len(labels[2,2])==20
    oldm=m0['invariant_multiplicity_forms']
    raw=[dm(array(dict(shape=(32,32),entries=e))) for e in mh['literal_exterior_four_correction']]
    G1,prior=replay(raw,oldm,left,right)
    assert all(G1[t].is_zero_matrix for t in TYPES)
    progress(f'replayed the same rank-zero correction on all isotypes: {[(x["type"],x["rank"]) for x in prior]}')
    M,params=map_rows(labels,S4i,m4,r,JOINT)
    assert M.shape[0]==696
    # The added homogeneous correction preserves the previous 296 cells.
    t=(2,2); S=da(C[t])*G1[t]*C[t]
    rhs=zeros(296,1).vstack(-flatten(S))
    M0=M.extract(list(range(296)),list(range(M.shape[1])))
    prev_rank=M0.rank()
    assert prev_rank==264
    for off,t,sp in [(0,(1,3),ql),(144,(3,1),qr)]:
        Tr,_=make_trace(M,t,sp)
        assert (Tr*M.extract(list(range(off,off+144)),list(range(M.shape[1])))).is_zero_matrix
    R,pc=M.hstack(rhs).rref(method='GJ')
    assert len(pc)==664 and max(pc)<M.shape[1],pc
    xx=obj_m(M.shape[1],1,{(pc[i],0):z for (i,j),z in R.to_dok().items() if j==M.shape[1]},M.domain)
    assert M*xx==rhs
    progress(f'complete projected map {M.shape}, rank {len(pc)}; 400 independent (3,3) directions after preserving all 296')
    next_raw=literal_certificate(params,xx,labels,r,S4i,m4,physical,rhs,types=JOINT)
    pp=[q+dm(array(dict(shape=(32,32),entries=e))) for q,e in zip(raw,next_raw)]
    G2,after=replay(pp,oldm,left,right)
    assert all(G2[t].is_zero_matrix for t in JOINT)
    mat=dict(prior_same_correction_forms={eid(t):entries(x) for t,x in G1.items()},
             extended_correction_forms={eid(t):entries(x) for t,x in G2.items()},
             additional_literal_correction=next_raw,one_literal_joint_correction=[entries(x) for x in pp],
             projected_kernel_entries=entries(M),parameter_coordinates=params,
             complete_joint_rank_pivot_columns=list(pc),linear_solution_before_Hermitian_symmetrization=entries(xx),
             right_hand_side=entries(rhs),factored_chart_transform_33=entries(C[2,2]))
    text=json.dumps(mat,separators=(',',':'))+'\n'
    out=dict(schema='p05-six-complement-chiral-plus-33-joint-zero-v1',source_Gram_receipt_sha256=hfirst,
             source_chiral_receipt_sha256=h,quotient_sha256=hq,
             prior_same_literal_correction_isotypes=prior,joint_literal_correction_isotypes=after,
             projected_kernel_shape=list(M.shape),previous_projection_rank=prev_rank,
             enlarged_joint_projection_rank=len(pc),rank_in_33_conditional_on_preserving_other_four_blocks=len(pc)-prev_rank,
             Q_tensor_L_contribution_to_33=0,direct_additional_rotation_checks=420,direct_joint_cells=696,
             rank_33=0,capacities_33=[7,6,5],one_joint_exact_witness=True,
             witness_matrix_sha256=sha256(text.encode()).hexdigest(),
             scope='pure-time fixed W returns; five jointly zero blocks; no full roster realization or tilt')
    with open(a.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(text)


if __name__=='__main__':main()
