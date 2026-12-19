"""Literal exterior cross coordinates and exact trace test for rank-four chiral lifts."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_complement_invisible_lift import hermitian_chart, realify
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_gauge_spin32 import eye, s
from p05_six_silent_one_form_exact import dm


def herm_basis(n):
    for i in range(n):
        yield dm(s.SparseMatrix(n,n,{(i,i):1}))
    for i in range(n):
        for j in range(i+1,n):
            for z in (1,s.I):
                yield dm(s.SparseMatrix(n,n,{(i,j):z,(j,i):s.conjugate(z)}))


def cross_block(X):
    return zeros(4,4).hstack(X).vstack(da(X).hstack(zeros(8,8)))


def chiral_lift(X,G):
    R=G.inv().hstack(X).vstack(da(X).hstack(da(X)*G*X))
    assert R==da(R) and R.rank()==4
    return R


def trace_map(X,Tr):
    F=[]
    for G in herm_basis(4):
        B=da(X)*G*X
        H=zeros(4,12).vstack(zeros(8,4).hstack(B))
        F.append(Tr*flatten(H))
    return realify(F[0].hstack(*F[1:]))


def bind_exterior(k,d,m,Tr):
    ty=TYPES[k]
    b=m['blocks'][ty]
    rows=d['rows']; ri={j:i for i,j in enumerate(rows)}
    ext=[(12,13),(28,29)][k]; ei={j:i for i,j in enumerate(ext)}
    other=sorted(set(range(30))-set(rows)-set(ext)); oi={j:i for i,j in enumerate(other)}
    base=mf(30,30,b['base'])
    cross=base.extract(rows,ext)
    ext2=base.extract(ext,ext)
    assert ext2==da(ext2) and ext2.det().x<0
    assert cross.extract([14,15],[0,1])==d['L'].extract([14,15],list(range(14)))*cross.extract(list(range(14)),[0,1])
    C={}; O={}; Z={}
    for ij,j,v in b['transfer']:
        a,l=divmod(ij,30)
        j=m['selected_high_rows'][j]
        v=s.sympify(v)
        if a in ri and l in ei:
            assert j//144==k
            p,q=divmod(j%144,12)
            assert p<4 and 4<=q<12
            C[(2*ri[a]+ei[l],j%144)]=v
        elif a in ei and l in ei:
            assert j==288+4*k+2*ei[a]+ei[l] and v==16
            Z[(ei[a],ei[l])]=v
        elif a in ri and l in oi and j<288:
            assert j//144==k
            O[(12*ri[a]+oi[l],j%144)]=v
    assert len(Z)==4
    HC=hermitian_chart()
    tr=realify(Tr*HC)
    trker=tr.nullspace(divide_last=True).transpose()
    assert tr.rank()==16 and trker.shape==(144,128)
    F=realify(dm(s.SparseMatrix(32,144,C))*HC)*trker
    R=realify(dm(s.SparseMatrix(192,144,O))*HC)*trker
    assert F.rank()==64 and R.rank()==64
    p=list(F.rref(method='GJ')[1])
    L=R.extract(list(range(384)),p)*F.extract(list(range(64)),p).inv()
    assert L*F==R
    x=[]
    for q in (1,s.I):
        for i in range(4):
            for j in range(8):
                V0=dm(s.SparseMatrix(4,8,{(i,j):q}))
                v=flatten(cross_block(V0))
                assert (Tr*v).is_zero_matrix
                x.append(realify(dm(s.SparseMatrix(32,144,C))*v))
    e=x[0].hstack(*x[1:])
    assert e.shape==(64,64) and e.rank()==64

    # Bind the spectator trace in the archived raw ordering:
    # in the bottom eight slots, grouped spectator slices are 4+4 on
    # the left and interleaved in 2+2 packets on the right.
    ids=([list(range(4)),list(range(4,8))] if k==0 else [[0,1,4,5],[2,3,6,7]])
    tv={(4*i+j,12*(4+u[i])+4+u[j]):s.Rational(1,4)
        for u in ids for i in range(4) for j in range(4)}
    assert Tr==dm(s.SparseMatrix(16,144,tv))
    B=dm(s.diag(1,1,-1,-1))
    G=dm(s.SparseMatrix(4,4,{(0,2):1,(2,0):1,(1,3):1,(3,1):1}))
    X0=dm(s.SparseMatrix(4,8,{(i,ids[0][i]):1 for i in range(4)}))
    X1=X0+dm(s.SparseMatrix(4,8,{(i,ids[1][i]):B[i,i].element.x for i in range(4)}))
    L0=trace_map(X0,Tr);L1=trace_map(X1,Tr)
    assert X0.rank()==X1.rank()==4 and L0.rank()==16 and L1.rank()==8
    pass_lift=chiral_lift(X1,G)
    assert (Tr*flatten(pass_lift)).is_zero_matrix
    return dict(isotype=ty,quad_rows=rows,exterior_rows=ext,other_rows=other,
                exterior_cross_base=entries(cross),exterior_base_two_square=entries(ext2),
                exterior_cross_from_chiral_offdiagonal_64_square=entries(e),
                other_chiral_cross_from_exterior_384_by_64=entries(L),
                spectator_slices_on_bottom_eight=ids,
                trace_obstructed_X_rank4=entries(X0),trace_obstructed_map=entries(L0),
                trace_feasible_X_rank4=entries(X1),trace_feasible_map=entries(L1),
                trace_feasible_chiral_rank4=entries(pass_lift))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--matrix',type=Path,required=True)
    a=p.parse_args()
    sf,_,_,refs=bind()
    r,h=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',refs['joint_transfer_receipt_sha256'])
    m,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    ra,hr=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    ma,ha=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',ra['witness_matrix_sha256'])
    data=[]
    for k,d in enumerate(sf):
        block=ma['blocks'][('2,4','4,2')[k]]
        assert not block['fixed_partial_trace']
        data.append(bind_exterior(k,d,m,mf(16,144,block['partial_trace_operator'])))
    blob=(json.dumps(data,separators=(',',':'))+'\n').encode()
    a.matrix.write_bytes(blob)
    rec=dict(schema='p05-rank-three-exterior-chiral-v1',**refs,trace_source_sha256=ha,
       fixed_exterior_inertia=[1,1,0],trace_free_cross_coordinate_rank=64,
       other_chiral_cross_already_determined_by_exterior_pair=True,
       generic_full_rank_offdiagonal_trace_operator_rank=16,
       fixed_rank_four_offdiagonal_requires_nonsingular_element_in_trace_operator_kernel=True,
       exact_obstructed_and_balanced_feasible_rank_four_controls=True,
       scope='generic chiral rank-four lift obstruction; not universal exclusion of saturated rank three',
       matrix_sha256=sha256(blob).hexdigest())
    a.out.write_text(json.dumps(rec,indent=2)+'\n')


if __name__=='__main__':
    main()
