"""Exclude both equal-nonzero octic orbits by a literal paired probe lift."""
import json, sympy as s
from itertools import combinations
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read
oct,oh=read('six-rank-four-outer-one-equal-nonzero-octic-20261202.json',
            '192a8ac913ac0322f9cef36e315854f0f2793befb8cc0928f458f03d785e8099')
c,ch=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',oct['input_hashes'][2])
r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',oct['input_hashes'][3])
tn,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',oct['input_hashes'][4])
rc,dh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',oct['input_hashes'][5])
A,B=[mf(6,4,a).to_Matrix() for a in tn['cases'][0]['outer_maps']]
D=[mf(3,6,a).to_Matrix() for a in rc['sides'][0]['invisible_coefficients_before_metric_weights']]
P,R=[s.Matrix.vstack(D[0][j,2:],D[1][j,2:])/4 for j in (0,2)]
Ji=A.row_join(B).col_join(P.row_join(R)).inv()
sf,_,_,source=bind()
G=mf(16,16,r['coframe_inverse']);mu=mf(2,2,r['right_middle_change']).to_Matrix()
t=s.Symbol('t')
def pp(pol,prime):
 return s.Poly.from_list([int(s.Rational(v).p)*pow(int(s.Rational(v).q),-1,prime)%prime for v in pol],t,modulus=prime)
def gs(x,prime,ii):
  x=s.sympify(x);a,b=x.as_real_imag()
  def f(a):
    n,d=map(int,a.as_numer_denom());return n*pow(d,-1,prime)%prime
  return (f(a)+ii*f(b))%prime
Hn=[];MB=[];Dlt=[];Bmat=[]
for i,(side,case) in enumerate(zip(sf,c['individual'])):
    B0=mf(16,6,case['base_cross_probes']).extract(range(14),range(6))
    Ba=[(G*da(k.extract(range(14),range(2,18)))*side['Si']*B0).to_Matrix() for k in side['K']]
    graph_join=G*mf(16,6,case['mismatch_adjoint_join'])
    for j, off in enumerate((2*i,4,12+2*i)):
        wanted=s.zeros(16,2)
        wanted[off:off+2,:]=mu if i==1 and j==1 else s.eye(2)
        assert graph_join.to_Matrix()[:,2*j:2*j+2] == wanted
    J=mf(14,6,case['chiral_free_probes'])
    iz=[(mf(3,14,x)*J).to_Matrix() for x in case['visible_invisible_factor_coefficients']]
    iz=[iz[0][h,:].col_join(iz[1][h,:])/a for h,a in enumerate((4,2,4))]
    assert iz[1][:,:2]==s.I*s.eye(2)/2 and iz[1][:,2:].is_zero_matrix
    assert Ba[1][4:12,2:].is_zero_matrix
    assert all(Ba[h][4:12,:2].is_zero_matrix and iz[h][:,:2].is_zero_matrix for h in (0,2))
    Dl=[iz[1][:,:2].inv()*iz[h][:,2:] for h in (0,2)]
    Hc=[Ba[h][:,2:]-Ba[1][:,:2]*d for h,d in zip((0,2),Dl)]
    MB.append([Ba[h][:,:2] for h in (0,2)])
    Hn.append(Hc)
    Dlt.append(Dl)
    Bmat.append(Ba[1][:,2:])
assert Hn[0][0][6:12,:]==A and Hn[0][1][6:12,:]==B
assert Hn[1][0][6:12,:]==B and Hn[1][1][6:12,:]==A
assert Dlt[0][0]==(s.I*s.eye(2)/2).inv()*P and Dlt[0][1]==(s.I*s.eye(2)/2).inv()*R

def polys(octcase,prime,ii):
    eps=octcase['sign']
    gp=pp(octcase['graph_polynomial'],prime);ap=pp(octcase['slot_ratio_polynomial'],prime)
    assert s.isprime(prime) and ii**2 % prime == prime-1
    assert gp.is_irreducible and gp.degree()==8 and not ap.is_zero
    assert ap.gcd(gp).is_one
    to=lambda x: s.Poly(gs(x,prime,ii),t,modulus=prime)
    tv=s.Poly(t,t,modulus=prime)
    def dot(v,M):
        return [sum((a*to(M[i,j]) for i,a in enumerate(v)),to(0)).rem(gp) for j in range(M.cols)]
    def add(*args):return [sum(v,to(0)).rem(gp) for v in zip(*args)]
    def mul(k,v):return [(k*x).rem(gp) for x in v]
    z0=[to(0)]*16
    unit=lambda j:z0[:j]+[to(1)]+z0[j+1:]
    gl=[to(1),tv];gr=dot(gl,mu)
    o1=gl+mul(ap,gr)+z0[4:]
    o2=z0[:12]+mul(eps*ap,gl)+mul(eps,gr)
    w=add(o1,o2)
    m=z0[:4]+gl+z0[6:]
    h=dot(w,Bmat[0]);assert dot(w,Bmat[1])==mul(eps,h)
    z=dot(h+[to(0)]*4,Ji)[6:]
    other=dot([to(0)]*4+h,Ji)[6:]
    assert (z[0]*other[1]-z[1]*other[0]).rem(gp).is_zero
    if all(a.is_zero for a in z): z=other
    assert any(not a.is_zero for a in z)
    def wh(v,h):return [(v[a]*h[b]-v[b]*h[a]).rem(gp) for a in range(len(h)) for b in range(a+1,len(h))]
    def minus(v,w):return add(v,mul(-1,w))
    def chooseh(v):return [wh(v,h)[k] for k in indices]
    j=next(j for j,e in enumerate(h) if not e.is_zero)
    indices=[k for k,ix in enumerate(combinations(range(4),2)) if j in ix]
    systems=[]
    checks=[]
    for i in (0,1):
        al=(to(1),eps*ap) if i==0 else (ap,to(eps))
        beta=mul(al[0].invert(gp),dot(w,MB[i][0]))
        for a in (0,1):
            hbeta=dot(beta,Dlt[i][a])
            # On u's physical outer slots, the middle-probe graph condition has
            # one projective linear equation per side and slot. Check the forced line
            # and at least one nonzero equation in each slot below, not by division.
            varvec=[z0[:off]+gr0+z0[off+2:] for off,gr0 in ((12*a,gl),(12*a+2,gr))]
            middlecoef=[wh(minus(dot(v,MB[i][a]),beta if k==i else [to(0)]*2),z)[0]
                        for k,v in enumerate(varvec)]
            assert not wh(minus(dot(w,MB[i][a]),mul(al[a],beta)),z)[0]
            checks.append([not z.is_zero for z in middlecoef])
            slope=al[a] if a==1 else to(0)
            midpoint=dot(m,Bmat[i]); outerpoint=dot(o2,Bmat[i])
            assert all(v.is_zero for v in midpoint)
            hzz=dot(z,Dlt[i][a])
            # w: H(w+q)+xi_i zD - alpha(w) * (Bmid(m) + tau Bmid(o2))
            W=[chooseh(dot(unit(j),Hn[i][a])) for j in range(6,12)]
            W += [[to(0)]*3 for _ in range(6)]
            W += [chooseh(hzz) if k==i else [to(0)]*3 for k in range(2)]
            W += [[to(0)]*3 for _ in range(2)]
            W += [chooseh(mul(-al[a],outerpoint)),[to(0)]*3]
            W += [chooseh(minus(mul(al[a],midpoint),dot(w,Hn[i][a])))]
            # u: H(m+tau*o2+r)+(beta+eta_i z)D - tau*slope*(Bmid(m)+tau Bmid(o2))
            U=[[to(0)]*3 for _ in range(6)]
            U += [chooseh(dot(unit(j),Hn[i][a])) for j in range(6,12)]
            U += [[to(0)]*3 for _ in range(2)]
            U += [chooseh(hzz) if k==i else [to(0)]*3 for k in range(2)]
            U += [chooseh(minus(dot(o2,Hn[i][a]),mul(slope,midpoint))),chooseh(mul(-slope,outerpoint))]
            U += [chooseh(mul(-1,add(dot(m,Hn[i][a]),hbeta)))]
            systems.extend(zip(*W));systems.extend(zip(*U))
    assert any(checks[0]) or any(checks[2])
    assert any(checks[1]) or any(checks[3])
    return gp,systems,checks
def cert(rows,g):
 a=[list(row) for row in rows]
 rr=0
 piv=[]
 inds=list(range(len(a)))
 det=g.one
 for j in range(len(a[0])):
   u=next((k for k in range(rr,len(a)) if not a[k][j].is_zero),None)
   if u is None: continue
   a[u],a[rr]=a[rr],a[u];inds[u],inds[rr]=inds[rr],inds[u]
   fac=a[rr][j]
   det=(det*fac).rem(g)
   inv=fac.invert(g)
   a[rr]=[(x*inv).rem(g) for x in a[rr]]
   for k in range(rr+1,len(a)):
     f=a[k][j]
     if not f.is_zero: a[k]=[(x-f*y).rem(g) for x,y in zip(a[k],a[rr])]
   piv.append(j); rr+=1
 return rr,piv,inds[:rr],det

def main():
    records=[]
    for case in oct['cases']:
        sign=case['sign']
        p,i={1:(241,64),-1:(173,80)}[sign]
        g,rows,checks=polys(case,p,i)
        coefficient_rank,_,_,_=cert([row[:-1] for row in rows],g)
        full_rank,columns,selected,det=cert(rows,g)
        assert len(rows)==24 and len(rows[0])==19
        assert coefficient_rank==14 and full_rank==15 and columns[-1]==18 and not det.is_zero
        records.append(dict(sign=sign, prime=p, i_image=i,
                            graph_mod_prime=list(map(int,g.all_coeffs())),
                            nonzero_middle_profile_coefficients=checks,
                            coefficient_rank_upper_bound=14,
                            joined_minor_rows=selected, joined_minor_columns=columns,
                            joined_minor_coefficients=list(map(int,det.all_coeffs()))))
    print(json.dumps(dict(octic_sha256=oh,literal_sources=[ch,rh,th,dh],source=source,
                          matrix_shape=[24,19],cases=records),indent=2))


if __name__=='__main__':
    main()
