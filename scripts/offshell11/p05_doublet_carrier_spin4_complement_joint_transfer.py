"""Apply the nonzero-high transfer to all nonscalar low multiplicity restrictions."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from p05_doublet_carrier_spin4_complement_gram import entries,kron
from p05_doublet_carrier_spin4_complement_rank4 import new_bases,obj_m
from p05_doublet_carrier_spin4_complement_rank33 import JOINT
from p05_doublet_carrier_spin4_complement_rank22_floor import adapted_basis,build_low,minor,mat_norm
from p05_doublet_carrier_spin4_complement_rank22_transfer import TYPES,branch_detectors,high_type
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import progress
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_gauge_spin32 import Data,eye,simp
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_euler_first_bracket import adj,old
from p05_six_silent_one_form_exact import dm

CAP={(0,0):(21,12,3),(0,2):(9,12,15),(1,1):(19,19,19),(2,0):(9,12,15)}


def rep(x):
    return f'{x[0]+1},{x[1]+1}'


def raw_holdouts(S0,P,H,ix,n,full,orig,first,done,order,x33):
    r0,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    known,_=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',r0['witness_matrix_sha256'])
    def d(x):return dm(array(dict(shape=(full,full),entries=x))).extract(ix,ix)
    S1=d(first);S2=d(done)
    assert S2==S0
    key=lambda a,b,t,c,x,y:(tuple(a),tuple(b),tuple(t),c,x,y)
    index={k:j for j,k in enumerate(order)}
    ks=[key(q['left_form'],q['right_form'],q['charge_type'],q['charge_copy'],q['left_form_copy'],q['right_form_copy'])
        for q in known['parameter_coordinates']]
    x1=[[index[ks[i]],j,v] for i,j,v in known['common_solution_before_Hermitian_symmetrization']]
    for x,ref in [(x1,S1-d(orig)),(x33,S2-S1)]:
        u=dm(array(dict(shape=(664,1),entries=x)))
        z=P*H*u
        Z=dm(array(dict(shape=(n,n),entries=[[q//n,q%n,str(z.domain.to_sympy(v))] for (q,_),v in z.to_dok().items()])))
        assert (Z+da(Z)).scalarmul(z.domain.convert(Fraction(1,2)))==ref
    return 2*n*n


def rank_bounds(S,P,rows,groups,cap):
    n=S.shape[0]
    piv=list(S.rref(method='GJ')[1])
    rg=len(piv)
    Y=S.extract(piv,piv)
    assert Y.det()
    rho=Fraction(str(mat_norm(Y.inv())))
    ss=set(piv)
    beta={t:Fraction(0) for t in TYPES}
    for (k,j),v in P.to_dok().items():
        i,l=divmod(k,n);g=high_type(rows[j])
        if i in ss and l in ss and g in beta:
            beta[g]+=Fraction(str(v.x*v.x+v.y*v.y))
    out=[]
    for c in range(3):
        if rg<=cap[c]:continue
        maximum=sum(beta[t]*r for t,r in zip(TYPES,(4,4,7-c)))
        out.append(dict(c=c,multiplicity_cap=cap[c],compression_rank=rg,
                        necessary_sum_squared_high_operator_norm_lower_bound=str(Fraction(rg-cap[c])/(rho*rho*maximum))))
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    r33,h33=read('p05_doublet_carrier_spin4_complement_rank33-20261202.json',
                '5f930ed5c7da0954ac2325825362feeded84957e8bc05cf4d5cfd5dd9b131da6')
    w,_=read('p05_doublet_carrier_spin4_complement_rank33_matrix-20261202.json',r33['witness_matrix_sha256'])
    fl,hf=read('p05_doublet_carrier_spin4_complement_rank22_floor-20261202.json',
                'f134b47ad9e067a5a09b56421b9de57a4c91d80d1a3569ce6434f539c30216e9')
    fw,_=read('p05_doublet_carrier_spin4_complement_rank22_floor_matrix-20261202.json',fl['witness_matrix_sha256'])
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',r33['quotient_sha256'])
    oldr,_=read('p05_doublet_carrier_spin4_complement_gram-20261202.json')
    oldm,_=read('p05_doublet_carrier_spin4_complement_gram_matrix-20261202.json',oldr['witness_matrix_sha256'])
    S0_ARCH=oldm['invariant_multiplicity_forms'];x33=w['linear_solution_before_Hermitian_symmetrization']
    pi=array(z['shaped_arrays']['quotient_pi']);pid=dm(pi)
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    _,kp,_,_=form_euler(d);U=simp(kp[0,0]*B[14:,12:])
    E=pid*kron(dm(eye(8)),dm(U))
    L=pid*kron(dm(eye(8)),dm(adj(d.A)*d.A))*da(pid)*da(E).nullspace(divide_last=True).transpose()
    _,_,(i4,m4),r,_,_,physical,left,right=new_bases(d,B,F,pi,E,U,L,types=JOINT,full=True)
    params=[(tuple(a),tuple(b),tuple(t),c,x,y) for a,b,t,c,x,y in w['parameter_coordinates']]
    sel=fw['selected_high_rows']
    H=dm(array(dict(shape=(696,664),entries=w['projected_kernel_entries']))).extract(sel,list(range(664)))
    Hi=H.inv()
    block={};details={}
    common={}
    for ty,cap in CAP.items():
        key=rep(ty)
        full={(0,0):48,(0,2):36,(1,1):68,(2,0):36}[ty]
        if ty==(1,1):
            ix=fw['adapted_index_in_68'];grp=fw['adapted_groups']
            P=dm(array(dict(shape=(2304,664),entries=fw['affine_transfer_entries'])))
        else:
            E0,Es,terms,ix,grp=adapted_basis(d,physical,r,ty)
            assert E0==left[ty] and Es==left[ty].extract(list(range(896)),ix)
            assert E0.shape[1]+(right[ty].shape[1] if ty in right else 0)==full
            A=build_low(terms,i4,m4,r,params)
            P=A*Hi
            assert P*H==A
        n=len(ix)
        S=dm(array(dict(shape=(full,full),entries=w['extended_correction_forms'][key]))).extract(ix,ix)
        assert n==S.shape[0] and S==da(S)
        DD=entries(P)
        hold=raw_holdouts(S,P,H,ix,n,full,S0_ARCH[key],w['prior_same_correction_forms'][key],
                          w['extended_correction_forms'][key],params,x33) if ty!=(1,1) else 0
        bounds=branch_detectors(S,DD,sel,[set(g['indices']) for g in grp])
        for b in bounds:
            b.pop('exceeds_19')
            rank=b['fixed_minor']['rank'] if b['fixed_minor'] else 0
            b['excluded_rosters']=[j for j in range(3) if rank>cap[j]]
            b['allowed_nonzero_types']=list(b['allowed_nonzero_types'])
            mark=tuple(b['allowed_nonzero_types'])
            for c in b['excluded_rosters']:common.setdefault(mark,{}).setdefault(c,[]).append(key)
        block[key]=dict(adapted_size=n,roster_caps=cap,nonzero_branch_fixed_minors=bounds,
                        transfer_shape=list(P.shape),literal_holdout_cells=hold,
                        rank_cap_aware_norm_necessities=rank_bounds(S,P,sel,grp,cap))
        details[key]=dict(adapted_indices=ix,groups=grp,base=entries(S),transfer=DD)
        progress(f'{key}: {n}, nonzero-only cases {[(a["allowed_nonzero_types"], None if a["fixed_minor"] is None else a["fixed_minor"]["rank"]) for a in bounds]}')
    body=json.dumps(dict(selected_high_rows=sel,blocks=details),separators=(',',':'))+'\n'
    out=dict(schema='p05-six-complement-joint-nonscalar-nonzero-transfer-v1',source_rank33_sha256=h33,
             source_vector_floor_sha256=hf,quotient_sha256=hq,vector_transfer_reused=True,
             added_literal_holdout_cells=sum(b['literal_holdout_cells'] for b in block.values()),
             isotypes=block,excluded_support_branches=[
                 dict(allowed_nonzero_types=list(k),roster_obstructions=v) for k,v in common.items()],
             witness_matrix_sha256=sha256(body.encode()).hexdigest(),
             scope='fixed W returns, exact cap-aware branch necessities; no global nonlinear fit and no claim beyond recorded branches')
    with open(a.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(body)


if __name__=='__main__':main()
