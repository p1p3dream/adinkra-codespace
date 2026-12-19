"""Isolate the mandatory (3,3) block even with arbitrary chiral perturbations."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_complement_rank22_floor import mat_norm
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_six_silent_one_form_exact import dm


def Q(x):
    return Fraction(str(x))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--receipt',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    raw=Path(a.receipt).read_bytes();r=json.loads(raw)
    mr=Path(a.matrix).read_bytes();m=json.loads(mr)
    assert sha256(mr).hexdigest()==r['witness_matrix_sha256']
    rows=m['selected_high_rows']
    result=[]
    for ty,w in r['isotypes'].items():
        branch=next(x for x in w['nonzero_branch_fixed_minors'] if x['allowed_nonzero_types']==['24','42'])
        M=branch['fixed_minor']
        n=w['adapted_size'];base=m['blocks'][ty]
        S=dm(array(dict(shape=(n,n),entries=base['base'])))
        Z=S.extract(M['rows'],M['columns'])
        assert str(Z.domain.to_sympy(Z.det()))==M['determinant']
        inv=Z.inv()
        rho2=Q(mat_norm(inv))*Q(mat_norm(inv.transpose()))
        sr=set(M['rows']);sc=set(M['columns'])
        P=dm(array(dict(shape=(n*n,664),entries=base['transfer'])))
        beta2=Fraction(0)
        for (k,j),v in P.to_dok().items():
            i,l=divmod(k,n)
            if i not in sr or l not in sc:continue
            src=high_type(rows[j])
            assert src not in ('24','42'),(ty,k,j)
            if src=='33':beta2+=Q(v.x*v.x+v.y*v.y)
        for c,u in enumerate(w['roster_caps']):
            if M['rank']<=u:continue
            result.append(dict(c=c,detector=ty,rank_at_zero_33=M['rank'],cap=u,rank_33_cap=7-c,
                inverse_norm_squared_bound=str(rho2),transfer_norm_squared_bound=str(beta2),
                necessary_33_squared_operator_norm=str(Fraction(M['rank']-u)/(rho2*beta2*(7-c)))))
    best=[max((x for x in result if x['c']==i),key=lambda x:Fraction(x['necessary_33_squared_operator_norm'])) for i in range(3)]
    print(json.dumps(dict(schema='p05-six-mandatory-33-transfer-floor-v1',joint_transfer_receipt_sha256=sha256(raw).hexdigest(),
        fixed_minors_exclude_33_zero_for_all_three=True,necessities=result,strongest_by_roster=best,
        scope='nonzero high test on fixed W, forces (3,3) nonzero and an exact norm floor with actual rank caps even under arbitrary chiral values; not a full rank-only exclusion'),indent=2))


if __name__=='__main__':main()
