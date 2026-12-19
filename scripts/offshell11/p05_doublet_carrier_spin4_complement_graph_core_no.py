"""Independent exact verification of the outer-zero graph/core obstruction."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind,mf,entries
from p05_doublet_carrier_spin4_complement_graph_family import extract_graph
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm


def cancellation(which,side,xi,gN,top,b0):
    # Which are paired-column indices in the seven-column (one-parity) atlas.
    # The left cancellation is a SUM in both cases.
    Z0=flatten(b0)+top*xi
    F=top*gN
    fr=side['null_free_variable_indices']
    ch=[i for i,k in enumerate(fr) if k<144]
    ke=[fr.index(k) for k in range(144,168)]
    assert len(ch)==96 and len(ke)==24
    V=[];Bs=[];d=F.domain
    I=d.from_sympy(s.I)
    for p in (0,1):
        q1=[14*j+2*which[0]+p for j in range(14)]
        q2=[14*j+2*which[1]+p for j in range(14)]
        C=F.extract(q1,list(range(120)))+F.extract(q2,list(range(120)))
        b=Z0.extract(q1,[0])+Z0.extract(q2,[0])
        rr=list(range(14))
        assert C.extract(rr,ch).is_zero_matrix
        lhs=C.extract(rr,[ke[j] for j in range(6*p,6*p+6)])
        rhs=C.extract(rr,[ke[j+12] for j in range(6*p,6*p+6)])
        assert rhs==lhs.scalarmul(-I)
        assert C.extract(rr,[ke[j] for j in list(range(6*(1-p),6*(1-p)+6))+list(range(6*(1-p)+12,6*(1-p)+18))]).is_zero_matrix
        V.append(lhs); Bs.append(b)
    assert V[0]==V[1]
    return V[0],Bs[0].hstack(Bs[1])


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    gf,h=read('p05_doublet_carrier_spin4_complement_graph_family-20261202.json',
              '627af12e90ff11e460d9f617e58a6ac871b4861a22507a5b9fe24dcba4cac3da')
    g,gh=read('p05_doublet_carrier_spin4_complement_graph_family_matrix-20261202.json',gf['certificate_matrix_sha256'])
    tr,th=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',gf['joint_transfer_sha256'])
    transfer,trh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',gf['joint_transfer_matrix_sha256'])
    tr0,t0h=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    tb,tbh=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',tr0['witness_matrix_sha256'])
    sf,T,N,refs=bind()
    F=T*N
    G,b,top,b0,rows,cols=extract_graph(0,'1,3',sf[0],F,tr,transfer,mf(16,144,tb['blocks']['2,4']['partial_trace_operator']))
    sg=g['blocks'][0]
    assert rows==sg['enlarged_rows'] and cols==sg['remaining_columns']
    assert rows==list(range(14,30)) and cols==list(range(14))
    assert G==mf(88,168,sg['graph_equations']) and b==mf(88,1,sg['graph_rhs'])
    x0=mf(168,1,sg['particular_solution'])
    gn=mf(168,120,sg['null_basis'])
    assert G*x0==b and (G*gn).is_zero_matrix and gn.rank()==120 and G.rank()==48
    # Replay the free coordinate identity so complex invisible row locations
    # are literal original coordinates, not arbitrary coordinates of a basis.
    assert gn.extract(sg['null_free_variable_indices'],list(range(120)))==dm(eye(120))
    assert x0.extract(sg['null_free_variable_indices'],[0]).is_zero_matrix
    pairs=[cancellation(j,sg,x0,gn,top,b0) for j in [(0,5),(2,4)]]
    Ks=[k*F for k in sf[0]['K']]
    R=[da(x)*sf[0]['Si'] for x in Ks]
    G00=R[0]*Ks[0];G22=R[2]*Ks[2];G02=R[0]*Ks[2]
    assert G00==da(G00) and G22==da(G22)
    delta=[G00-G22,G02,da(G02)]
    v=[flatten(a) for a in delta]
    M=v[0].hstack(*v[1:]); pin=list(M.transpose().rref(method='GJ')[1]);assert len(pin)==3
    Mi=M.extract(pin,[0,1,2]).inv()
    lit=[(R[j]*V,R[j]*B) for V,B in pairs for j in [0,2]]
    lam=[-1,1,-s.I,-s.I]
    multiple=[G00.domain.from_sympy(s.sympify(x)) for x in lam]
    fits=[]
    for j,((A,B),l) in enumerate(zip(lit,multiple)):
        d=flatten(A-G00.scalarmul(l))
        q=Mi*d.extract(pin,[0])
        assert M*q==d,(j,q.to_Matrix())
        fits.append([str(q.to_Matrix()[i,0]) for i in range(3)])
    annih=[lit[j][1].scalarmul(multiple[0])-lit[0][1].scalarmul(multiple[j]) for j in range(1,4)]
    H=annih[0].hstack(*annih[1:])
    det=H.det();assert H.shape==(6,6) and det
    # On full visible support, check whether the two 16-square tests really
    # force the plus/kernel embedding rather than assuming swap parity.
    joint=[]
    for t in sf:
        L=t['L'].extract([14,15],list(range(14)))
        fl=[(L*x-y).extract([0,1],list(range(2,18))) for x,y in zip(t['K'],t['Z'])]
        joint.append(fl[0].vstack(*fl[1:]))
    A=joint[0].vstack(joint[1])
    TN=F.extract(list(range(2,18)),list(range(6)))
    assert (A*TN).is_zero_matrix and A.rank()==10 and TN.rank()==6
    data=dict(cancellation_order=[[0,5],[2,4]],original_parity_columns=[[[0,10],[1,11]],[[4,8],[5,9]]],
            V_and_B=[dict(V=entries(V),B=entries(B)) for V,B in pairs],
            core_matrices=dict(G00=entries(G00),G22=entries(G22),G02=entries(G02)),
            coefficient_order=['G00-G22','G02','G02^dagger'],coefficients=fits,
            six_column_annihilator=entries(H),annihilator_inverse=entries(H.inv()),
            joint_raw_visible_graph_coefficients=entries(A),forced_joint_graph_kernel=entries(TN))
    text=json.dumps(data,separators=(',',':'))+'\n'
    out=dict(schema='p05-six-outer-zero-graph-core-branch-obstruction-v1',
             source_graph_receipt_sha256=h,source_graph_matrix_sha256=gh,
             source_joint_transfer_receipt_sha256=th,source_joint_transfer_matrix_sha256=trh,
             source_trace_matrix_sha256=tbh,
             tested_left_tensor='1,3',coefficients_lambdas=list(map(str,lam)),
             exact_original_transfer_and_shared_invisible_conjugation_checked=True,
             exact_modulo_outer_core_compressions=True,annihilator_rank=6,
             annihilator_determinant=str(H.domain.to_sympy(det)),
             rank_assumption_on_W=False,rank_assumption_on_chiral=False,
             both_raw_graph_ranks=[x.rank() for x in joint],joint_raw_graph_rank=10,
             joint_visible_kernel_dimension=6,joint_kernel_equals_plus_TN=True,
             first_unforced_rank_two_core_branch='outer 4x4 core has rank one and middle 2x2 core vanishes',
             certificate_matrix_sha256=sha256(text.encode()).hexdigest(),
             scope='closes the outer-zero rank-two graph/core branch of fixed returns, not the alternate rank-one outer core or higher ranks')
    with open(a.matrix,'w') as f:f.write(text)
    with open(a.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')


if __name__=='__main__':main()
