#!/usr/bin/env python3
"""Bind the literal trait vector pair and verify its two-generator correction."""
import json
from hashlib import sha256
from fractions import Fraction as F
from collections import defaultdict

import p05_full32_cartan_rotation_gauge_second_order as S

L, N, B, PT = S.L, S.N, S.B, S.PT
SECOND = '46e1fa354422481f6881a5a584f2d8b6d43ca010dd4db1057ef142e619bf7b77'
ROT = '84d2736dbfd4e3f4fd9474a0f5aae8f798376a73beb05c094d30c14c89246bf5'


def read(name, expected):
    data=(L.P05/f'p05_full32_cartan_{name}-20261203.json').read_bytes()
    assert sha256(data).hexdigest()==expected
    return json.loads(data)


def digest(v):
    return sha256(json.dumps([(k,str(c)) for k,c in sorted(v.items())]).encode()).hexdigest()


def polynomial_at(poly,x):
    return sum(c*x**j for j,c in enumerate(poly))


def projectors():
    data={}
    for j in (2,3):
        values=[sum(x*(x+9-2*i) for i,x in enumerate(
            [F(j,2)]*r+[F(j,2)-1]*(5-r))) for r in range(6)]
        assert len(set(values))==6 and values==sorted(values)
        poly=[F(1)]
        for v in values[:-1]:
            nxt=[F(0)]*(len(poly)+1)
            for i,c in enumerate(poly):
                nxt[i]-=v*c/(values[-1]-v)
                nxt[i+1]+=c/(values[-1]-v)
            poly=nxt
        assert [polynomial_at(poly,w) for w in values]==[0]*5+[1]
        data[j]={'possible_casimir_eigenvalues':list(map(str,values)),
                 'projector_coefficients_ascending':list(map(str,poly))}
    return data


def normalize(expr):
    z=defaultdict(int)
    for degree,name,scale in expr:
        z[degree,name]+=scale
    return [(degree,name,c) for (degree,name),c in sorted(z.items()) if c]


def derivative(expr,rules):
    return normalize((j+k,v,a*b) for j,n,a in expr for k,v,b in rules[n])


def chain_identities():
    # These symbols are actual cochains identified below by coefficient lifts.
    rules={'T':[(0,'dT',1)], 'W':[(0,'G',1)], 'G':[], 'dT':[],
           'E':[(0,'G',1)]}
    h=[(2,'W',1),(0,'dT',-1)]
    image_S=[(2,'E',1),(2,'W',-1),(0,'dT',1)]
    assert derivative(h,rules)==[(2,'G',1)]
    assert not derivative(image_S,rules)
    assert not derivative(rules['E'],rules)
    # Extend inclusion by E->W and S->T. This checks the S equation in A.
    assert normalize((j,('W' if n=='E' else n),c)
                     for j,n,c in image_S)==rules['T']
    return {'dh_equals_delta_squared_g':True,'d_squared_E_and_S_zero':True,
            'chain_map_to_A_on_E_and_S':True}


def main():
    rec=read('rotation_gauge_second_order',SECOND)
    rot=read('null_rotation_obstruction',ROT)
    z=S.Z
    assert not L.d(z,PT)
    nm=rot['literal_obstruction_minor']
    assert nm['columns'][-1]==9 and F(nm['determinant'])
    assert all(z.get((r,v,tuple(m),e),0)==F(row[-1])
               for (r,v,m,e),row in zip(nm['rows'],nm['matrix']))
    U=[v for r,q in enumerate((20,25,8)) for v in N.panel(
        2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
    u=L.lin(map(F,rec['first_order']['particular_coefficients']),U)
    assert digest(u)==rec['first_order']['particular_evaluation_sha256']
    omega=S.normal(u)
    assert L.d(u,PT)==L.lin([-1],[S.normal(z)])
    assert omega and not L.d(omega,PT) and not S.normal(omega)
    # The order-two rational left row is re-bound to this literal omega.
    so=rec['second_order']
    rows=[(r,v,tuple(m),e) for r,v,m,e in so['selected_rows']]
    coeff=[{i:F(c) for i,c in row} for row in so['selected_augmented_rows_sparse']]
    detector={i:F(c) for i,c in so['left_detector_nonzeros']}
    assert [sum(c*coeff[i].get(w,0) for i,c in detector.items())
            for w in range(122)]==[0]*121+[1]
    assert all(row.get(121,0)==omega.get(k,0) for k,row in zip(rows,coeff))
    ob=sum(c*omega.get(rows[i],0) for i,c in detector.items())
    assert ob==1
    print(json.dumps({
        'schema':'p05-full32-cartan-changed-vector-complex-v1',
        'first_normal_sha256':S.FIRST_SHA,'order_two_sha256':SECOND,'rotation_sha256':ROT,
        'null_cartan_point':PT,'support':{'z':len(z),'u':len(u),'omega':len(omega)},
        'evaluation_sha256':{k:digest(v) for k,v in [('z',z),('u',u),('omega',omega)]},
        'verified_Cartan_coefficients':{
            'd0_z':0,'d0_u_plus_D_z':0,'D_u_equals_omega':True,'d0_omega':0,'D_omega':0},
        'literal_order_two_detector_on_omega':str(ob),
        'coefficient_section_projectors':projectors(),
        'chain_identities':chain_identities(),
        'h0':{'ghost':3,'radical_count':2,'connecting_input':'minus literal z'},
        'g0':{'ghost':4,'radical_count':6,'connecting_input':'literal omega'},
        'scope':'Pinned trait and tested compact vector summand; no global completion.'
    },indent=2))


if __name__=='__main__':
    main()
