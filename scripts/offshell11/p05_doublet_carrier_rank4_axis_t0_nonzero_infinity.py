"""Exact leading units for the seven nonzero axis infinity directions."""
import argparse
import json

from flint import nmod_poly
import sympy as s

from p05_doublet_carrier_rank4_axis_t0_fraction_free import load,AXIS
from p05_doublet_carrier_rank4_axis_t0_affine_line import field
from p05_doublet_carrier_rank4_axis_t0_parameter_block import SLICE
from p05_doublet_carrier_rank4_axis_curve_branch import raw,det,mm,sub,cols,const

P=13
AXIS_VALS=([6,1],[1,-3,1],[4,5,-4,0,1])


class Elem:
    def __init__(self,R,c):
        self.R=R
        Q,E=R
        self.c=Q(c)%E

    def coerce(self,v):
        return v if isinstance(v,Elem) else Elem(self.R,v)

    def __add__(self,v):
        return Elem(self.R,self.c+self.coerce(v).c)
    __radd__=__add__

    def __neg__(self):return Elem(self.R,-self.c)
    def __sub__(self,v):return self+-self.coerce(v)
    def __rsub__(self,v):return -self+v

    def __mul__(self,v):
        return Elem(self.R,self.c*self.coerce(v).c)
    __rmul__=__mul__

    def __pow__(self,n):
        if not n:return self.coerce(1)
        a=self**(n//2)
        return a*a*self if n%2 else a*a

    def inverse(self):return Elem(self.R,self.c.inverse_mod(self.R[1]))

    def vec(self):return [self.c[i]for i in range(4)]


def infinity_polynomial():
    x1,x2,x3=s.symbols("x1 x2 x3")
    z=s.symbols("z")
    R=s.Poly(s.sympify(load(AXIS)["monic_resultant_mod_13"].replace("^","**")),
             x1,x2,x3,modulus=P)
    pol=s.Poly(sum(v*z**q[2]for q,v in R.terms()if q[1]==0 and sum(q)==8),
               z,modulus=P)
    f=nmod_poly([int(pol.nth(i))for i in range(9)],P); f*=pow(int(f[8]),-1,P)
    pred=nmod_poly([0,1],P)
    for s0 in AXIS_VALS:pred*=nmod_poly(s0,P)
    assert f==pred and f.gcd(f.derivative()).degree()==0
    return [int(v)for v in f]


def down(F,val):
    if val.is_zero():return 0
    q=val**((P**F.degree()-1)//(P-1))
    return int(q.polynomial()[0])%P


def actual(q):
    return [int(v)%P for v in q.polynomial()]


def run_factor(coeffs,controls):
    F,K=field([i%P for i in coeffs])
    Z=F.gen()
    x0=[F(0),F(1),F(0),Z]
    L=K.gen()
    C=const(1)
    J0,PF,_,_,_=C

    def profile(k,v):
        y1=10*(L-5*v)
        norms=[[[K(a)]for a in x0], [[K(1)],[y1],[K(v)],[K(4)]]]
        return det(cols(*(mm(sub(J0,range(4*k,4*k+4),range(4*j,4*j+4)),mm(PF[i][j],norms[i]))
                         for i in range(2) for j in range(2))))

    pairs=[]
    for k in range(2):
        m,z,p=[profile(k,v)for v in (-1,0,1)]
        pairs.append((7*(p+m)-z,7*(p-m),z))
    (a,b,c),(d,e,f)=pairs
    lam=a*e-d*b
    mu=a*f-d*c
    E=mu*mu-lam*(b*f-e*c)
    assert E.degree()==4
    lead=E[4]
    assert not lead.is_zero()
    Em=lead.inverse()*E
    B=K,Em
    lc=Elem(B,lam)
    assert lc.c.gcd(Em).degree()==0
    y2=-Elem(B,mu)*lc.inverse()
    y1=10*(Elem(B,L)-5*y2)
    y0=[Elem(B,1),y1,y2,Elem(B,4)]
    # Both normals are reduced at w=0. The homogeneous leading scaling
    # has already been extracted from the original left and right inputs.
    _,_,DH,QH,R=raw(C,[0,0,0,0,0],0,left_normal=[Elem(B,v)for v in x0],right_normal=y0)
    assert R.c.is_zero()
    scales=4*Elem(B,lead*lead)*lc

    def norm(g):
        cs=[(g*Elem(B,L**k)).vec()for k in range(4)]
        return det([list(row)for row in zip(*cs)])

    ns=norm(scales)
    nd=norm(DH)
    assert not ns.is_zero()
    assert not nd.is_zero()
    g4=-ns**21*nd
    assert not g4.is_zero()
    # Det in the finite L-basis; translations from L to ell are unipotent.
    G=[DH,DH*Elem(B,L),DH*Elem(B,L**2),(scales**11)*QH]
    g5=-(lead.inverse()**3)*(ns**21)*det([list(row)for row in zip(*[g.vec()for g in G])])
    for name,degree,g in (("g4",1844,g4),("g5",2061,g5)):
        coeff=controls[name]
        assert max(len(c)-1+j for j,c in enumerate(coeff))==degree
        v=F(0)
        for j,row in enumerate(coeff):
            i=degree-j
            if 0<=i<len(row):
                v+=row[i]*Z**j
        assert v==g
    return dict(infinity_factor_monic_coefficients=[int(i)%13 for i in coeffs],
                degree=F.degree(),left_infinity_coordinate=actual(Z),
                a0=actual(lead),
                quartic_monic_coefficients=[actual(Em[k])for k in range(5)],
                lambda1_initial=[actual(lam[k])for k in range(2)],
                norm_initial_right_scale=actual(ns),
                norm_initial_DH=actual(nd),
                g4=dict(pole_order=1844,leading=actual(g4),norm_down=down(F,g4)),
                g5=dict(first_possible_pole_order=2061,leading=actual(g5),
                        norm_down=down(F,g5),leading_nonzero=not g5.is_zero()))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out")
    a=p.parse_args()
    inf=infinity_polynomial()
    controls=load(SLICE)["exact_coefficients_results"]["completed_equations"]
    factors=[run_factor(f,controls)for f in AXIS_VALS]
    g4=int(s.prod(f["g4"]["norm_down"]for f in factors))%P
    g5=int(s.prod(f["g5"]["norm_down"]for f in factors))%P
    out=dict(split_prime=13,axis_sha256=AXIS[1],monic_infinity_polynomial=inf,
             fixed_slice_control_sha256=SLICE[1],fixed_slice_top_form_agrees_at_nonzero_factors=True,
             factors=factors,nonzero_direction_count=7,
             g4_nonzero_direction_total_pole=7*1844,
             g4_nonzero_direction_product_of_leading_units=g4,
             g5_nonzero_direction_total_pole=7*2061,
             g5_nonzero_direction_product_at_order_7x2061=g5,
             scope="Seven nonzero infinity branches only, over F13(b). The Z=0 factor is not included.")
    txt=json.dumps(out,indent=2)+"\n"
    if a.out:
        with open(a.out,"w")as o:o.write(txt)
    print(txt,end="")


if __name__=="__main__":
    main()
