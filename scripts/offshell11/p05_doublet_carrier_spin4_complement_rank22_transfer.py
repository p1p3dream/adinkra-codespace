"""Bounded rank-aware necessities from the exact (2,2) affine transfer."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_complement_rank22_floor import minor,mat_norm
from p05_doublet_carrier_spin4_returns import da,read
from p05_six_silent_one_form_exact import dm

TYPES=('24','42','33')


def high_type(i):
    if i<144:return '24'
    if i<288:return '42'
    if i<296:return 'forbidden'
    return '33'


def branch_detectors(S,P,selected,groups):
    dim=S.shape[0]
    masks={t:set() for t in TYPES}
    for i,j,_ in P:
        t=high_type(selected[j])
        if t in masks:masks[t].add(divmod(i,dim))
    out=[]
    for n in range(1,4):
        for subset in combinations(TYPES,n):
            zero=set().union(*(masks[t] for t in subset))
            stable=[{j for j in range(dim) if (i,j) not in zero} for i in range(dim)]
            # Literal fixed compressions from unions of the invariant chart
            # groups, plus one-sided greedy growth. No optimality claim.
            candidates=set()
            for k in range(1,len(groups)+1):
                for gs in combinations(groups,k):
                    rows=tuple(sorted(set().union(*gs)))
                    cols=tuple(sorted(set.intersection(*(stable[i] for i in rows))))
                    if cols:
                        candidates.add((rows,cols))
                        # The Hermitian support is symmetric.
                        candidates.add((cols,rows))
            for src in range(dim):
                rr=[src];cc=set(stable[src]);pool=set(range(dim))-{src}
                while cc and pool:
                    candidates.add((tuple(sorted(rr)),tuple(sorted(cc))))
                    c,t=max(((min(len(rr)+1,len(cc&stable[k])),len(cc&stable[k]),-k),k) for k in pool)
                    if not c[0]:break
                    rr.append(t);cc&=stable[t];pool.remove(t)
            best=None
            for rr,cc in sorted(candidates,key=lambda x:(-min(map(len,x)),x)):
                if best and min(len(rr),len(cc))<=best['rank']:break
                sub=S.extract(list(rr),list(cc))
                r=sub.rank()
                if r and (best is None or r>best['rank']):
                    m=minor(sub,r)
                    ri=[rr[x] for x in m['rows']];ci=[cc[x] for x in m['columns']]
                    assert not any((x,y) in zero for x in ri for y in ci)
                    best=dict(rank=r,rows=ri,columns=ci,determinant=m['determinant'])
            out.append(dict(allowed_nonzero_types=list(subset),fixed_minor=best,
                            exceeds_19=best is not None and best['rank']>19))
    return out


def literal_transfer_holdouts(w,P):
    oldr,_=read('p05_doublet_carrier_spin4_complement_gram-20261202.json')
    oldm,_=read('p05_doublet_carrier_spin4_complement_gram_matrix-20261202.json',oldr['witness_matrix_sha256'])
    r4,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    m4,_=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',r4['witness_matrix_sha256'])
    r33,_=read('p05_doublet_carrier_spin4_complement_rank33-20261202.json')
    m33,_=read('p05_doublet_carrier_spin4_complement_rank33_matrix-20261202.json',r33['witness_matrix_sha256'])
    ix=w['adapted_index_in_68']
    def sub(x):
        return dm(array(dict(shape=(68,68),entries=x))).extract(ix,ix)
    g0=sub(oldm['invariant_multiplicity_forms']['2,2'])
    g1=sub(m33['prior_same_correction_forms']['2,2'])
    g2=sub(m33['extended_correction_forms']['2,2'])
    def index(a,b,t,c,x,y):return tuple(a),tuple(b),tuple(t),c,x,y
    order={index(*x):i for i,x in enumerate(w['invariant_parameter_order'])}
    prm4=[index(x['left_form'],x['right_form'],x['charge_type'],x['charge_copy'],
                x['left_form_copy'],x['right_form_copy']) for x in m4['parameter_coordinates']]
    x4=[[order[prm4[i]],j,v] for i,j,v in m4['common_solution_before_Hermitian_symmetrization']]
    x33=m33['linear_solution_before_Hermitian_symmetrization']
    A=dm(array(dict(shape=(2304,664),entries=w['low_kernel_entries'])))
    sel=w['selected_high_rows']
    H=dm(array(dict(shape=(696,664),entries=m33['projected_kernel_entries']))).extract(sel,list(range(664)))
    for src,target in ((x4,g1-g0),(x33,g2-g1)):
        x=dm(array(dict(shape=(664,1),entries=src)))
        z=P*H*x
        assert z==A*x
        Z=dm(array(dict(shape=(48,48),entries=[[i//48,i%48,str(z.domain.to_sympy(v))]
                    for (i,_),v in z.to_dok().items()])))
        half=z.domain.convert(Fraction(1,2))
        assert (Z+da(Z)).scalarmul(half)==target
    return 2*48*48


def main():
    p=argparse.ArgumentParser();p.add_argument('--floor',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    raw=Path(a.matrix).read_bytes();w=json.loads(raw)
    r0=Path(a.floor).read_bytes();report=json.loads(r0)
    assert sha256(raw).hexdigest()==report['witness_matrix_sha256']
    S=dm(array(dict(shape=[48,48],entries=w['principal_48'])))
    DD=w['affine_transfer_entries'];selected=w['selected_high_rows']
    P=dm(array(dict(shape=[2304,664],entries=DD)))
    rows=set(w['principal_minor_indices'])
    groups=[set(x['indices']) for x in w['adapted_groups']]
    out=branch_detectors(S,DD,selected,groups)
    hold=literal_transfer_holdouts(w,P)
    piv=w['principal_minor_indices']
    Y=S.extract(piv,piv)
    assert Y==da(Y) and Y.det()
    rho=Fraction(str(mat_norm(Y.inv())))
    beta2={t:Fraction(0) for t in TYPES}
    for (i,j),v in P.to_dok().items():
        l,k=divmod(i,48);t=high_type(selected[j])
        if l in rows and k in rows and t in beta2:beta2[t]+=Fraction(str(v.x*v.x+v.y*v.y))
    caps=[(4,4,k) for k in (7,6,5)]
    # If rank <=19, the 38-square compressed final form has nullity >=19.
    # The correction has ||delta||_F² >=19/rho² on its orthonormal kernel.
    # Cauchy/Schur and Hermitian rank bounds: ||H||_F²<=r ||H||_2².
    thresh=[]
    for c,x in enumerate(caps):
        ub=sum(beta2[t]*k for t,k in zip(TYPES,x))
        thresh.append(dict(c=c,ranks=dict(zip(TYPES,x)),
            necessary_sum_squared_high_operator_norm_lower_bound=str(Fraction(19)/(rho*rho*ub))))
    print(json.dumps(dict(schema='p05-six-rank22-nonzero-high-transfer-necessities-v1',
        floor_receipt_sha256=sha256(r0).hexdigest(),floor_matrix_sha256=sha256(raw).hexdigest(),
        exact_holdout_cells_against_two_saved_literal_corrections=hold,
        literal_support_detectors=out,principal_invertible_dimension=len(piv),target_max_rank=19,
        inverse_operator_norm_upper_bound=str(rho),transfer_frobenius_operator_norm_squared_bounds={k:str(v) for k,v in beta2.items()},
        rank_cap_aware_thresholds=thresh,
        scope='rank-aware necessary magnitude inequality and exact literal fixed minors only; no unrestricted nonzero cap exclusion unless explicitly witnessed'),indent=2))


if __name__=='__main__':main()
