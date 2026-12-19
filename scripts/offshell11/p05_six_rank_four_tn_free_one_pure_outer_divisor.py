"""Eliminate the TN lifts on the one-pure genus-one profile; keep all exceptional fibres."""
import json
import sympy as s
from p05_six_rank_four_tn_free_one_pure_curve import OUT,frames,read,J
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Hn,Dlt,Bmat
from sympy.polys.matrices import DomainMatrix as DM
import subprocess
atlas,ah=read('six-rank-four-tn-free-one-pure-curve-20261202.json','18d454a36c756c15f75e30615563c805a7c7955a593c907d62df11f9ca6ec7bd')
u,v=s.symbols('u v')
R=s.QQ_I.poly_ring(u,v)
def dm(m):return DM.from_Matrix(m).convert_to(R).to_dense()
def column(m,i):return m.extract(range(m.shape[0]),[i])
def minor(m,rows,cols):return m.extract(rows,cols)
def sel(m,rows):return m.extract(rows,range(m.shape[1]))
def cof(m):
 return DM.from_list([[(-1)**(i+j)*m.extract([k for k in range(4) if k!=j],[k for k in range(4) if k!=i]).det() for j in range(4)] for i in range(4)],R)
def compute(i, *, transverse=False, normal_column=0, middle=0, infinity=(False,False), responses=None):
 """Return the curve, lift determinant and the two open-chart pivots."""
 j=1-i; case=atlas['cases'][i]
 H=responses if responses is not None else [s.Matrix([[0,1] if inf else [1,x]])*s.Matrix(B).applyfunc(s.sympify) for x,B,inf in zip([u,v],case['response_frames'],infinity)]
 E=s.diag(*H)*J
 def tab(k):return dm(s.Matrix.vstack(*[E[:,4*l:4*l+4]*frames[k][l] for l in (0,1)]))
 M=tab(j); Q=sel(M,[2,3,0,1])
 gp,gq=[minor(Z,range(4),[0,1]) for Z in [tab(i),Q]]
 T=gp.hstack(gq); dis=T.det()
 # normal to M in the original channel order
 n=column(cof(M),normal_column); z=dm(s.Matrix([[-R.to_sympy(n[3,0].element),R.to_sympy(n[2,0].element)]]))
 proj=dm(s.eye(4)).scalarmul(dis)-gq*sel(cof(T),[2,3])
 # corrected reads in paired order on the non-pure side
 hw=[dm(h) for h in H]
 old=Hn[i][0][6:12,:].row_join(Hn[i][1][6:12,:])
 assert old.rank()==6
 nd=dm(s.Matrix.hstack(*old.nullspace())); assert nd.shape==(8,2)
 def tn(B):
    z=B.extract([0,1],range(4)).hstack(B.extract([2,3],range(4)))*nd
    return z.extract([0],range(2)).transpose().vstack(z.extract([1],range(2)).transpose())
 assert all(Hn[i][k]==Hn[j][1-k] and Hn[i][k][OUT,:].is_zero_matrix for k in (0,1))
 delta=dm(s.eye(2)[:,j:j+1])*z
 corrections=(delta*dm(Dlt[j][1])).vstack(delta*dm(Dlt[j][0]))
 C=tn(column(gq,0)*hw[i]).hstack(tn(column(gq,1)*hw[i]),tn(proj*column(Q,2+middle)*hw[j]),tn(proj*corrections))
 # Basis uses first middle entry of z for alpha. Include graph/chart drops.
 if transverse:
    # Modulo the pure line, the graph offset is the top of adj(T) on
    # the last two coefficient columns, with det(T) already absorbed.
    top=sel(cof(T),[0,1])
    Y=[column(Q,2+middle)*hw[j],corrections]
    V=dm(E[:,4:8]*Bmat[i][OUT[4:],:]).vstack(hw[i])
    extra=[[V.vstack(sel(top*y,[r])).det() for y in Y] for r in (0,1)]
    checks=[]
    for k in (0,1):
        opposite=dm(frames[i][1-k].nullspace()[0])
        allowed=(dm(frames[i][k])*opposite).hstack(dm(frames[j][k])*n)
        checks.append(allowed.extract([0,1],[0,1]).det())
        checks.append(minor(tab(i),[2*k,2*k+1],[0,1]).det())
    return M.det(),C,dis,z[0,middle].element,extra,checks
 return M.det(),C.det(),dis,z[0,middle].element
def export(p):
 return '+'.join('('+str(c.x)+'+ii*('+str(c.y)+'))*u^'+str(k[0])+'*v^'+str(k[1]) for k,c in p.to_dict().items())
def certificate(i):
 f,d,g,z=compute(i)
 assert f and d and g and z
 code='ring S=(0,ii),(u,v),dp; minpoly=ii^2+1; short=0;\n'
 code+='\n'.join('poly '+k+'='+export(p)+';' for k,p in zip('fdgz',(f,d,g,z)))+'\n'
 code+='''poly r=resultant(f,d,v); poly a=resultant(f,g,v); poly b=resultant(f,z,v);
 poly e=r div gcd(r,b); poly c=diff(diff(f,v),v);
 poly p=e*a*b*c; poly sf=p div gcd(p,diff(p,u));
 print(deg(r));print(deg(gcd(r,b)));print(deg(sf));
 print(e/leadcoef(e));print(a/leadcoef(a));print(b/leadcoef(b));print(c/leadcoef(c));
 quit;'''
 out=subprocess.run(['Singular','-q'],input=code,text=True,capture_output=True,check=True)
 vals=out.stdout.splitlines()
 assert not out.stderr.strip() and len(vals)==7 and vals[:3]==['34','6','44'], vals[:3]
 return dict(pure_side=i,curve_bidegree=f.degrees(),lift_determinant_bidegree=d.degrees(),
             raw_resultant_degree=34,distinct_finite_u_bound=44,
             monic_u_polynomials=dict(zip(['residual_degree_28','graph_pivot_norm','normal_pivot_norm','v_infinity'],vals[3:])),
             u_infinity='retain both curve points, counted with multiplicity')


if __name__=='__main__':
 print(json.dumps(dict(profile_receipt=ah,cases=[certificate(i) for i in (0,1)],
                       scope='TN-free one-pure case with both pure-slot graph-plus-middle reads rank two; necessary only'),
                  indent=2))
