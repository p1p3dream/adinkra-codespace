"""Exclude the four TN-free, both-pure planes by the exact shared-core rank cap."""
import json
from itertools import combinations, product
from sympy.polys.matrices import DomainMatrix
import sympy as s
import numpy as np
import subprocess
from sympy.polys.polyclasses import ANP
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,Bmat,Hn,Dlt,A,B,mu,G,sf
from p05_doublet_carrier_spin4_returns import da,read
r,hh=read('p05_doublet_carrier_rank4_both_two_middle_two_pure_atlas-20261202.json',
          '879e1f95302f612ea03ff7de6917ba8573b864caf4299e823e9c1e145ea7e0ae')
t,u=s.symbols('t u'); kw={'h3':s.I*t,'t':t}
Q=s.QQ_I
pol=s.Poly(s.sympify(r['real_parameter_quartic'],locals=kw),t,domain=Q)
mod=pol.rep.to_list()
def el(v):return ANP(s.Poly(v,t,domain=Q).rem(pol).rep.to_list(),mod,Q)
def cv(M):return np.array([[el(v) for v in row] for row in M.tolist()],dtype=object)
one,zero=map(el,(1,0))
Z=lambda a,b:np.full((a,b),zero,dtype=object)
def rr(M, stop=None):
 N=M.copy(); piv=[]
 for i in range(N.shape[1] if stop is None else stop):
  r=len(piv)
  k=next((k for k in range(r,N.shape[0]) if not N[k,i].is_zero),None)
  if k is None:continue
  N[[r,k],:]=N[[k,r],:]
  N[r,i:]/=N[r,i]
  for k in range(N.shape[0]):
   if k!=r and not N[k,i].is_zero: N[k,i:]-=N[r,i:]*N[k,i]
  piv.append(i)
  if len(piv)==N.shape[0]:break
 return N,piv
def nul(M):
 rr0,pv=rr(M)
 f=[k for k in range(M.shape[1]) if k not in pv];K=Z(len(f),M.shape[1])
 for i,j in enumerate(f):
  K[i,j]=one
  for k,l in enumerate(pv):K[i,l]=-rr0[k,j]
 assert all(v.is_zero for v in (K@M.T).flat)
 return K,f
OUTER=[0,1,2,3,12,13,14,15]
J=cv(Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv())
h=cv(s.Matrix([[s.sympify(v,locals=kw) for v in r['response']]]))
beta=cv(s.Matrix([[s.sympify(v,locals=kw) for v in row] for row in r['graph_offsets'][0]]))
H=np.block([[h,Z(1,4)],[Z(1,4),h]])
V=Z(4,16);V[:2,OUTER]=H@J
V[2,4]=one;V[3,5]=one
D=np.vstack([cv(A.row_join(B)),H])
P=np.hstack([V@cv(Hn[0][j])+np.vstack([Z(2,4),beta@cv(Dlt[0][j])]) for j in (0,1)])
R,p=rr(np.column_stack([D.T,-P.T]),8)
assert p==list(range(8))
V[:,6:12]=R[:,8:].T[:,:6]
hc=next(i for i,v in enumerate(h[0]) if not v.is_zero)
matrices=[];gram=[];GG=G.to_Matrix()
for i,side in enumerate(sf):
 readouts=[]
 for j in (0,1,2):
  if j==1:
   g=V[:,4:6] if i==0 else V[:,4:6]@cv(mu)
   o=V@cv(Bmat[i])
  else:
   k=j//2;g=V[:,12*k+2*i:12*k+2*i+2]
   o=V@cv(Hn[i][k])+np.vstack([Z(2,4),beta@cv(Dlt[i][k])])
  q=o[:,hc:hc+1]/h[0,hc]
  assert all(v.is_zero for v in (q@h-o).flat)
  readouts.append(np.hstack([g,q]))
 M=np.vstack(readouts)
 N,ff=nul(M.T);assert N.shape==(9,12)
 matrices.append((M,N,ff))
 k=[xx.extract(range(14),range(2,18)) for xx in side['K']]
 gram.append([[GG*(da(x)*side['Si']*y).to_Matrix()*GG.conjugate().T for y in k] for x in k])
join=np.hstack([m[0] for m in matrices]); K,j=nul(join.T)
assert K.shape==(7,12)

def conj(M):
 return np.vectorize(lambda v:ANP([Q.dtype(z.x,-z.y) for z in v.to_list()],mod,Q),otypes=[object])(M)
def enc(a,var):
 expr=sum((Q.to_sympy(q)*var**k for k,q in enumerate(reversed(a.to_list()))),s.S.Zero)
 return expr
def to(M,var):
 return np.vectorize(lambda a:enc(a,var),otypes=[object])(M)
def ser(v):
 z=s.Poly(v,u,t,domain=Q).as_expr()
 # Avoid an ungrouped exponent before a rational division in Singular syntax.
 return str(z).replace('**','^').replace('I','ii').replace('^2/','^(2)/').replace('^3/','^(3)/').replace('^4/','^(4)/')
pcode='ring S=(0,ii),(u,t),dp;\nminpoly=ii^2+1;\nideal I='+ser(pol.as_expr())+','+ser(pol.as_expr().subs(t,u))+';\nqring T=std(I);\n'
# Compose N with V before pairing. This keeps the exported basis just 9 by 48.
for i,(_,N,_) in enumerate(matrices):
 left=np.hstack([to(N[:,4*j:4*j+4]@V,t) for j in range(3)])
 right=np.hstack([to(conj(N[:,4*j:4*j+4]@V),u) for j in range(3)])
 base=s.BlockMatrix(gram[i]).as_explicit()
 def matrix(name,M):
  return f'matrix {name}[{M.shape[0]}][{M.shape[1]}]='+','.join(ser(a) for a in np.array(M,dtype=object).flat)+';\n'
 pcode+=matrix(f'L{i}',left)+matrix(f'R{i}',right)+matrix(f'G{i}',base)
 pcode+=(f'matrix C{i}=L{i}*G{i}*transpose(R{i}); ideal M{i}=minor(C{i},2); '
         f'ideal Z{i}=std(ideal(0)); ideal RM{i}=reduce(M{i},Z{i}); size(RM{i});\n')
pcode+='quit;\n'

out=subprocess.run(['Singular','-q'],input=pcode,text=True,capture_output=True,check=True)
assert out.stdout.splitlines()==['0','0'] and not out.stderr.strip(), (out.stdout,out.stderr)

p,ii=337,148
assert s.isprime(p) and ii*ii%p==p-1
def rational(z):
    a,b=map(int,z.as_numer_denom())
    return a*pow(b,-1,p)%p
def scalar(z,sg):
    a,b=z.as_real_imag()
    return (rational(a)+sg*ii*rational(b))%p
P=s.Poly.from_list([scalar(a,1) for a in pol.all_coeffs()],t,modulus=p)
roots=[i for i in range(p) if P.eval(i)%p==0]
assert len(roots)==4 and P.degree()==4 and P.gcd(P.diff()).is_one

def evalmat(M,root,sg):
    def v(a):
        out=0
        for q in a.to_list():
            out=(out*root+scalar(Q.to_sympy(q),sg))%p
        return out
    return s.Matrix(np.vectorize(v,otypes=[object])(M).tolist())

def dm(M):
    return DomainMatrix.from_Matrix(M).convert_to(s.GF(p))

def left_kernel(M):
    r,piv=dm(M.T).rref()
    rr0=r.to_Matrix()
    f=[i for i in range(M.rows) if i not in piv]
    N=s.zeros(len(f),M.rows)
    for i,j in enumerate(f):
        N[i,j]=1
        for k,l in enumerate(piv):
            N[i,l]=-rr0[k,j]%p
    assert ((N*M)%p).is_zero_matrix
    return N

def detmod(M):
    return int(dm(M).det())%p

def minor(M):
    _,columns=dm(M).rref()
    _,rows=dm(M[:,list(columns)].T).rref()
    d=detmod(M.extract(rows,columns))
    return rows,columns,d

base=[[[g.applyfunc(lambda x:scalar(x,1)) for g in row] for row in side] for side in gram]
bundles={}
for root,sg in product(roots,[1,-1]):
    W=evalmat(V,root,sg)
    S=evalmat(K,root,sg)
    N=[evalmat(m[1],root,sg) for m in matrices]
    assert dm(S).rank()==7 and all(dm(k).rank()==9 for k in N)
    bundles[root,sg]=(W,S,N)

records=[]
for r,l in product(roots,repeat=2):
    VA,KA,NA=bundles[r,1]
    VB,KB,NB=bundles[l,-1]
    gg=[s.BlockMatrix([[VA*g*VB.T for g in row] for row in side]).as_explicit()%p for side in base]
    D=KA*(gg[0]-gg[1])*KB.T%p
    ir,ic,d0=minor(D)
    assert len(ir)==len(ic)==2 and d0
    # Build radicals using only the corresponding two independent rows/columns.
    # These pivots lift at this prime. The exact rank is at most two by the
    # zero-metric Gram check, so the same null spaces work in characteristic zero.
    F=(left_kernel(D[:,list(ic)])*KA)%p
    L=(left_kernel(D[list(ir),:].T)*KB)%p
    assert F.rows==L.rows==5
    rows=[]
    for i in (0,1):
        for A0,B0 in ((F,NB[i]),(NA[i],L)):
            cols=[]
            for a,b in product(range(4),repeat=2):
                z=sum((A0[:,4*j+a]*B0[:,4*j+b].T*wt for j,wt in enumerate((1,2,1))),
                      s.zeros(A0.rows,B0.rows))%p
                cols.append(z.reshape(z.rows*z.cols,1))
            rows.append(s.Matrix.hstack(*cols))
    U=s.Matrix.vstack(*rows)
    ir1,ic1,d1=minor(U)
    assert len(ir1)==len(ic1)==15 and d1
    free=next(j for j in range(16) if j not in ic1)
    v=s.zeros(16,1)
    v[free]=1
    col=(-U.extract(ir1,ic1).inv_mod(p)*U[list(ir1),free:free+1])%p
    for k,j in enumerate(ic1):
        v[j]=col[k]
    assert ((U*v)%p).is_zero_matrix
    W=v.reshape(4,4)
    coeff=[]; labels=[]
    for i in (0,1):
        A0=-NA[i]*gg[i]*NB[i].T%p
        B0=NA[i]*s.diag(W,2*W,W)*NB[i].T%p
        for j,k in product(combinations(range(9),2),repeat=2):
            a=A0.extract(j,k);b=B0.extract(j,k)
            assert a.det()%p==0
            c0=(a+b).det()-b.det()
            c1=b.det()
            coeff.append([int(c0)%p,int(c1)%p])
            labels.append((i,j,k))
    cc=s.Matrix(coeff)
    ir2,ic2,d2=minor(cc)
    assert len(ir2)==len(ic2)==2 and d2
    records.append(dict(root=r,adjoint_root=l,difference_minor=[ir,ic,d0],
                        radical_minor=[ir1,ic1,d1],free_metric_coordinate=free,
                        divided_minor_labels=[labels[i] for i in ir2],
                        divided_minor_table=[[int(k) for k in coeff[i]] for i in ir2],
                        divided_minor_det=d2))
print(json.dumps(dict(atlas_sha256=hh,exact_zero_metric_minor_counts=[0,0],
                      common_kernel_dimension=7,individual_kernel_dimensions=[9,9],
                      prime=p,i_image=ii,roots=roots,pairs=records),indent=2))
