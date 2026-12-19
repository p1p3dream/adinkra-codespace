"""Literal outer rank-one / middle-zero obstruction with arbitrary rank-two inertia."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind,mf,entries
from p05_doublet_carrier_spin4_complement_graph_family import extract_graph
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import eye,s
from p05_six_silent_one_form_exact import dm


def sum_pair(columns,output,sg,b,f,free):
    """Rebuild canceled (constant, physical invisible) data from original map."""
    d=f.domain;I=d.from_sympy(s.I)
    chil=[i for i,k in enumerate(free) if k<144]
    K=[free.index(k) for k in range(144,168)]
    assert len(chil)==96 and len(K)==24
    V=[];B=[]
    for p in (0,1):
        j,k=[2*a+p for a in columns]
        a0=[14*i+j for i in output];a1=[14*i+k for i in output]
        C=f.extract(a1,list(range(120)))+f.extract(a0,list(range(120))).scalarmul(sg)
        c=b.extract(a1,[0])+b.extract(a0,[0]).scalarmul(sg)
        rr=list(range(len(output)))
        assert C.extract(rr,chil).is_zero_matrix
        Dr=C.extract(rr,[K[i] for i in range(6*p,6*p+6)])
        Di=C.extract(rr,[K[i+12] for i in range(6*p,6*p+6)])
        assert Di==Dr.scalarmul(-I)
        other=list(range(6*(1-p),6*(1-p)+6))
        assert C.extract(rr,[K[i] for i in other+[j+12 for j in other]]).is_zero_matrix
        V.append(Dr);B.append(c)
    assert V[0]==V[1]
    return V[0],B[0].hstack(B[1])


def one_side(k,ty,sf,F,t,w,trace,arch):
    G,b,top,z0,rows,cols=extract_graph(k,ty,sf,F,t,w,trace)
    assert G==mf(88,168,arch['graph_equations']) and b==mf(88,1,arch['graph_rhs'])
    x=mf(168,1,arch['particular_solution']);N=mf(168,120,arch['null_basis'])
    free=arch['null_free_variable_indices']
    assert G*x==b and (G*N).is_zero_matrix and G.rank()==48
    assert N.extract(free,list(range(120)))==dm(eye(120)) and x.extract(free,[0]).is_zero_matrix
    base=flatten(z0)+top*x; modes=top*N
    sg=1 if k==0 else -1
    outer=[sum_pair(ab,range(8),sg,base,modes,free) for ab in ((0,5),(2,4))]
    Vmid,Bmid=sum_pair((1,3),range(8,14),sg,base,modes,free)
    K=[X*F for X in sf['K']]
    R=[da(X)*sf['Si'] for X in K]
    G00=R[0]*K[0];G22=R[2]*K[2];G02=R[0]*K[2];G11=R[1]*K[1]
    gg=[G00,G22,G02,da(G02),G11]
    W0=[flatten(a) for a in gg];W=W0[0].hstack(*W0[1:])
    pick=list(W.transpose().rref(method='GJ')[1]);assert len(pick)==5
    Wi=W.extract(pick,list(range(5))).inv()
    d=G00.domain;I=d.from_sympy(s.I)
    Ram=R[1].extract(list(range(6)),list(range(8,14)))
    A_mid=Ram*Vmid;T_mid=Ram*Bmid
    assert A_mid==G11.scalarmul(I)
    T=[];Ac=[];fit=[];lams=[]
    for V,B in outer:
        for a in (0,2):
            ra=R[a].extract(list(range(6)),list(range(8)))
            X=ra*V;Y=ra*B
            var=Wi*flatten(X).extract(pick,[0])
            assert W*var==flatten(X)
            u=[var.to_dok().get((i,0),d.zero) for i in range(5)]
            fit.append([str(d.to_sympy(x)) for x in u])
            lams.append(u[0]+u[1]);T.append(Y);Ac.append(X)
    sign=[d.from_sympy(s.sympify(a)) for a in ([ -1,1,-s.I,-s.I] if k==0 else [1,-1,-s.I,-s.I])]
    assert lams==sign
    D=[T[i].scalarmul(lams[0])-T[0].scalarmul(lams[i]) for i in (1,2,3)]
    DD=D[0].hstack(*D[1:])
    assert DD.shape==(6,6) and DD.det()
    # Normalized q0=e0, q2=e1. After the middle cancellation and
    # removal of lambda_j H, each outer residual is supported on its
    # own row and has the SAME row vector for the two channels of a pair.
    U=[]
    for a in (0,2):
        v=[]
        for j in range(a,a+2):
            c=[d.from_sympy(s.sympify(q)) for q in fit[j]]
            # P†A_j P - lambda_j H = -epsilon sum c_i q_a q_b†.
            v.append(dm(s.Matrix(2,2,[-d.to_sympy(c[0]),-d.to_sympy(c[2]),
                                     -d.to_sympy(c[3]),-d.to_sympy(c[1])])))
        assert v[0].extract([1],[0,1]).is_zero_matrix
        assert v[1].extract([0],[0,1]).is_zero_matrix
        assert v[0].extract([0],[0,1])==v[1].extract([1],[0,1])
        U.append(entries(v[0].extract([0],[0,1])))
    tsh=[t-T_mid.scalarmul(l/(2*I)) for t,l in zip(T,lams)]
    mm=[]
    for a in (0,2):
        x,y=tsh[a],tsh[a+1]
        mm.extend((zeros(6,2).vstack(x),y.vstack(zeros(6,2)),x.vstack(-y)))
    Ann=mm[0].hstack(*mm[1:])
    det=Ann.det()
    assert Ann.shape==(12,12) and det
    out=dict(isotype=ty,outer_lambdas=[str(d.to_sympy(x)) for x in lams],
             middle_cancel_identity='R1 Vmid = i G11',q_normalization_annihilator_rank=6,
             q_normalization_annihilator_determinant=str(d.to_sympy(DD.det())),
             final_stacked_annihilator_rank=12,final_stacked_annihilator_determinant=str(d.to_sympy(det)),
             both_parity_columns_literal=True,all_cross_rectangles_using_shared_physical_W=True)
    arrays=dict(isotype=ty,outer_cancellation_V_B=[dict(V=entries(v),B=entries(b)) for v,b in outer],
         middle_cancellation_V_B=dict(V=entries(Vmid),B=entries(Bmid)),T_mid=entries(T_mid),
         outer_fit_coefficients_G00_G22_G02_G02adj_G11=fit,outer_T_j=[entries(y) for y in T],
         normalized_rank_one_residual_rows=U,T_hat_j=[entries(y) for y in tsh],
         normalization_annihilator=entries(DD),final_annihilator=entries(Ann),final_inverse=entries(Ann.inv()))
    return out,arrays


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    prior,hp=read('p05_doublet_carrier_spin4_complement_graph_core_no-20261202.json',
                  '39ae07a405cd91d59d6e8d7f294c3a63ed9c7fbaa508d37d0593eb0608eb0e2d')
    gf,h=read('p05_doublet_carrier_spin4_complement_graph_family-20261202.json',prior['source_graph_receipt_sha256'])
    g,gh=read('p05_doublet_carrier_spin4_complement_graph_family_matrix-20261202.json',gf['certificate_matrix_sha256'])
    tr,th=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',gf['joint_transfer_sha256'])
    w,wh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',gf['joint_transfer_matrix_sha256'])
    t0,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    t1,_=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',t0['witness_matrix_sha256'])
    sf,T,N,_=bind()
    r=[];data=[]
    for k,ty in enumerate(('1,3','3,1')):
        X,Y=one_side(k,ty,sf[k],T*N,tr,w,mf(16,144,t1['blocks'][('2,4','4,2')[k]]['partial_trace_operator']),g['blocks'][k])
        r.append(X);data.append(Y)
    enc=json.dumps(dict(tensor_data=data),separators=(',',':'))+'\n'
    out=dict(schema='p05-six-forced-TN-outer-rankone-middle-zero-no-v1',
        source_outer_zero_receipt_sha256=hp,source_graph_receipt_sha256=h,source_graph_matrix_sha256=gh,
        source_joint_transfer_receipt_sha256=th,source_joint_transfer_matrix_sha256=wh,
        rank_two_signature_arbitrary=True,normalized_q_basis_forced_by_rank6_cancellation=True,
        scopes_tested=r,rank_assumptions_on_invisible_or_chiral=False,
        previous_and_current_branch_combination='all rank-two H33 fail the fixed-return rank-nine c=0 tensor gate',
        certificate_matrix_sha256=sha256(enc.encode()).hexdigest(),
        scope='fixed original W returns and c=0 rank-nine tensor caps. Neither higher H33 ranks nor other W return families are excluded.')
    with open(a.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(enc)


if __name__=='__main__':main()
