#!/usr/bin/env python3
"""Independent mixed three-form curl test, internal-zero G2 seven sector."""
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as s

from p05_lambda_coefficient_ambiguity import sign_of_permutation

ROOT=Path(__file__).resolve().parents[2]
P05=ROOT/'docs/11d-offshell-work/P05'
PDF=P05/'source/2101.11671v3.pdf'
PDF_SHA='e910579e39907a281f07cd285524fc8b0bf1d60a4eaef1251fc8ac1c1644014d'
CONTROL_SHA='086a9ecc89e308833b1cbf60aaf681c4e2dc465002a07048e938b2117116d9c3'
I=s.I
SPIN=tuple(product(range(2),repeat=2))
CURL=tuple(combinations(SPIN,2))
E=s.Matrix([[0,1],[-1,0]])  # epsilon_lower; upper is its inverse.
PAULI=(s.eye(2),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1))
ORIENTED=(((0,1,2),1),((0,3,4),1),((0,5,6),1),((1,3,5),1),
          ((1,4,6),-1),((2,3,6),-1),((2,4,5),-1))
phi={z:c*sign_of_permutation(z) for u,c in ORIENTED for z in permutations(u)}
G=s.Matrix(7,21,lambda k,m:phi.get((k,*tuple(combinations(range(7),2))[m]),0))
# G2 seven projector on independent antisymmetric pairs. The contraction
# phi^{kij} W_ij has a factor of two when summing only i < j.
Pr7=G.T*G/3
Pr14=s.eye(21)-Pr7


def odd_tables():
    d=[s.zeros(16) for _ in range(4)]
    w=[s.zeros(16) for _ in range(4)]
    for j,mask in product(range(4),range(16)):
        bit=1<<j
        sign=(-1)**((mask&(bit-1)).bit_count())
        if mask&bit:d[j][mask^bit,mask]=sign
        else:w[j][mask|bit,mask]=sign
    return d,w


def tables(p):
    P=sum((p[j]*PAULI[j] for j in range(4)),s.zeros(2))
    d,w=odd_tables()
    T=[sum((I*P[a,b]*w[2+b] for b in range(2)),s.zeros(16)) for a in range(2)]
    B=[sum((I*P[a,b]*w[a] for a in range(2)),s.zeros(16)) for b in range(2)]
    D=[d[a]+T[a] for a in range(2)]
    Db=[-d[2+b]-B[b] for b in range(2)]
    Q=[d[a]-T[a] for a in range(2)]
    Du=[-D[1],D[0]]
    Bu=[-Db[1],Db[0]]
    D2=sum((Du[a]*D[a] for a in range(2)),s.zeros(16))
    B2=sum((Db[b]*Bu[b] for b in range(2)),s.zeros(16))
    C={a:(D[a[0]]*Db[a[1]]-Db[a[1]]*D[a[0]])/2 for a in SPIN}
    # Source C.2c and its conjugate on real V_ij. The square orders
    # are D^alpha D_alpha and Db_dot Db^dot as in Appendix A.
    W=[-B2*D[a]/4 for a in range(2)]
    Wb=[-D2*Db[b]/4 for b in range(2)]
    return P,Q,C,W,Wb


def exterior_curl(P,v):
    return [s.expand(P[a]*v[b]-P[b]*v[a]) for a,b in CURL]


def projected_column(p,mask,epsilon,pair,target):
    P,Q,C,W,Wb=tables(p)
    m=tuple(combinations(range(7),2)).index(pair)
    # Single raw V_ij unit column (and its forced antisymmetric partner).
    V=s.eye(21)[:,m]
    # Eq. (2.2c): X and V^k vanish on this domain.
    measured={a:G[target,m]*(Q[epsilon]*C[a])[0,mask]/3 for a in SPIN}
    # C.9d, (2.5), (2.6), (2.8a) on this column:
    # X,Hhat,S,calW and chi_(ijk) vanish. W_hat=chi_(ij)=W_(ij).
    w=[A[0,mask]*V for A in W]
    wb=[A[0,mask]*V for A in Wb]
    J=[-I*G*v for v in w]          # -(i/2) times all ordered ij.
    Jb=[I*G*v for v in wb]
    lam=[2*I*v for v in J]
    lamb=[-2*I*v for v in Jb]
    psi_i=[(v-2*G*z)/12 for v,z in zip(lam,w)]  # Eq. (2.6b).
    psi_ij=[-Pr14*v for v in w]                # Eq. (2.6d).
    psib_ij=[-Pr14*v for v in wb]
    assert all(v.is_zero_matrix for v in psi_i)
    assert all((G*v).is_zero_matrix for v in psi_ij+psib_ij)
    # Source A.1 gives (epsilon sigma_bar lambda)_(alpha,dot)
    # = -2 epsilon_lower[alpha] bar_lambda_lower[dot].
    # The two mixed gravitino terms project to zero on this column:
    # Eq. 2.6c vanishes; the internal term lies entirely in the 14.
    aux={a:-2*E[a[0],epsilon]*lamb[a[1]][target] for a in SPIN}
    return exterior_curl(P,measured),exterior_curl(P,aux),any(not v.is_zero_matrix for v in psi_ij+psib_ij)


def polynomial_sector_check(coeff):
    # After the nonzero raw-column fit, check the full spinor/momentum
    # operator on the projected seven. G2 separates as G/3 on V and G
    # on its W, so this is sufficient for every internal column.
    P,Q,C,W,Wb=tables(s.symbols('p0:4'))
    checked=nonzero=0
    for e in range(2):
        direct={a:(Q[e]*C[a]).row(0) for a in SPIN}
        aux={a:-12*E[a[0],e]*Wb[a[1]].row(0) for a in SPIN}
        for a,b in CURL:
            u=P[a]*direct[b]-P[b]*direct[a]
            v=P[a]*aux[b]-P[b]*aux[a]
            for x,y in zip(u,v):
                assert s.expand(x-coeff*y)==0
                checked+=1
                nonzero+=s.expand(y)!=0
    assert nonzero
    return dict(rational_polynomial_cells=checked,nonzero_auxiliary_cells=nonzero)


def main():
    assert sha256(PDF.read_bytes()).hexdigest()==PDF_SHA
    raw=(P05/'four-charge-control.json').read_bytes()
    assert sha256(raw).hexdigest()==CONTROL_SHA
    old=json.loads(raw)
    assert len(old['checks'])==27 and all(old['checks'].values())
    assert G*G.T==3*s.eye(7) and G*Pr14==s.zeros(7,21)
    # Cross-check the actual source spinor-to-vector conversion, with
    # eta=(-,+,+,+), rather than setting a polarization normalization.
    for a,b in product(SPIN,repeat=2):
        assert sum(v*M[a]*M[b] for v,M in zip((-1,1,1,1),PAULI))==-2*E[a[0],b[0]]*E[a[1],b[1]]
    # Bind chiral supersymmetry to Q acting on the defining potential.
    # The fit uses a single nonzero curl cell; distinct raw prepotential
    # columns, spinor labels and momenta remain out of that fit.
    training=((1,0,0,0),7,0,(0,1),2)
    holdouts=(((1,0,0,1),11,1,(1,4),6),
              ((2,1,1,0),7,1,(2,3),6),
              ((2,1,-1,0),11,0,(0,5),6))
    d,h,nn=projected_column(*training)
    assert nn
    k=next(i for i,x in enumerate(h) if x)
    coeff=s.simplify(d[k]/h[k])
    assert coeff and all(s.expand(x-coeff*y)==0 for x,y in zip(d,h))
    assert -coeff!=coeff and s.expand(d[k]+coeff*h[k])!=0
    records=[]
    for col in (training,*holdouts):
        d,h,nn=projected_column(*col)
        assert nn and any(h)
        good=[s.expand(x-coeff*y) for x,y in zip(d,h)]
        wrong=[s.expand(x+coeff*y) for x,y in zip(d,h)]
        assert not any(good) and any(wrong)
        records.append(dict(momentum=col[0],theta_mask=col[1],epsilon_upper_index=col[2],
                            internal_pair=col[3],target_seven_index=col[4],
                            gravitino_14_nonzero_before_projection=nn,
                            direct_curl=list(map(str,d)),auxiliary_curl=list(map(str,h)),
                            residual=list(map(str,good)),wrong_sign_residual=list(map(str,wrong))))
    print(json.dumps(dict(schema='p05-source-derived-lambda-threeform-curl-g2-seven-v1',
        source_pdf_sha256=PDF_SHA,reused_four_charge_receipt_sha256=CONTROL_SHA,
        internal_momentum=[0]*7,used_source_equations=['2.2c','2.5','2.6','2.8a','A.1','A.2',
        'B.4','C.2c','C.9','C.11a'],
        coefficient_of_auxiliary_in_variation=str(coeff),fitted_curl_cell=CURL[k],
        fixed_curl_order=CURL,training=records[0],holdouts=records[1:],
        symbolic_seven_sector=polynomial_sector_check(coeff),
        scope='Chiral parameter, projected G2 seven of mixed curl on raw V_ij columns at zero internal momentum. Conjugate follows on real columns; not an all-prepotential identity.'),
        separators=(',',':')))


if __name__=='__main__':main()
