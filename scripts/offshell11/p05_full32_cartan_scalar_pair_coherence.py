#!/usr/bin/env python3
"""Compact scalar second homotopy on both slots of the actual Cartan presentation."""
import json,subprocess,shutil
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import p05_full32_cartan_spinor_input_homotopies as J
T=J.T;L=J.L;N=J.N;B=J.B;S=J.S;PT=J.PT;cl=B.cl
O=T.O; h=J.h
read=T.A.read
lin=L.lin
d=T.d
D=T.D
def C_R(x,normal=False):
 out=defaultdict(F)
 for (r,u,m,e),c in x.items():
  s,k=divmod(e,16)
  if not normal:
   if k not in m:
    q=(k,)+m
    out[r,u,tuple(sorted(q)),s]+=c*cl.pc.sign(q)*(-1)**u.bit_count()
  else:
   j=15-k
   if j in m:
    i=m.index(j)
    out[r,u,m[:i]+m[i+1:],s]+=c*h[k]*(-1)**(i+u.bit_count())
 return B.clean(out)
def C_action(x,by):
 out=defaultdict(F)
 for (r,u,m,e),c in x.items():
  s,k=divmod(e,16)
  pts=((v,J.A[k][v].get(s,0)) for v in range(9)) if by=='A' else ((t,J.Bret[k].get((s,t),0)) for t in range(16))
  for i,b in pts:
   if b:out[r,u,m,i]+=c*b
 return B.clean(out)
def value_sha(x):
 return T.A.digest(x)
def build(exe):
 rr=read('rotation_gauge_second_order',T.A.SECOND)
 sp=read('spinor_input_homotopies','95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71')
 full=read('omega_traceless_full_trait','8f59b002e2c73363060417aa1c5261c1f86a0b3cc3783231ff2df858eb3d7bd7')
 tr=read('omega_trace_length_one','350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001')
 us=[v for r,q in enumerate((20,25,8)) for v in N.panel(2,r,PT,S.groups[0 if r==1 else (r and 2 or 1)],q,False,count=4)]
 u=lin(map(F,rr['first_order']['particular_coefficients']),us);z=S.Z; om=D(u)
 C0=[v for r in range(2) for v in T.basis(1,r,exe)]
 C1=[v for r in range(2) for v in T.basis(3,r,exe)]
 a=J.Q.trace(lin(map(F,tr['first_cleanup_coefficients_before_trace_projection']),C0))
 c0=T.high(lin(map(F,full['c0_coefficients']),C0))
 c1=T.high(lin(map(F,full['c1_coefficients']),C1))
 q=lin([1,-1],[D(c1),T.high(T.both(u,True))])
 assert value_sha(q)==full['constant_primitive_evaluation_sha256']
 hv_e=T.raw(q);hv_s0=T.raw(lin([1,1],[a,c0]));hv_s1=T.raw(c1)
 p0=lin([1,-1],[D(a),J.Q.trace(lin([1,1],[T.both(u,False),T.both(z,True)]))])
 p1=lin([-1],[J.Q.trace(T.both(u,True))])
 assert [value_sha(p0),value_sha(p1)]==tr['primitive_evaluation_sha256']
 X=[v for r,k in enumerate((40,18)) for v in J.basis(r,k,exe)]
 hs_s=lin(map(F,sp['H_s_constant_coefficients']),X)
 assert value_sha(hs_s)==sp['H_s_evaluation_sha256']
 hs_e0=lin([1,-1,-1,-1],[D(hs_s),J.R(p1),J.R(p0,True),J.ret(u)])
 hs_e1=lin([-1],[J.R(p1,True)])
 assert [value_sha(hs_e0),value_sha(hs_e1)]==sp['H_e_evaluation_sha256_by_delta_degree']
 return (hv_e,hv_s0,hv_s1),(hs_e0,hs_e1,hs_s),(p0,p1)
def polynomial(*terms):
 z=defaultdict(list)
 for power,scale,vec in terms:z[power].append((scale,vec))
 if not z:return []
 return [lin([x for x,v in z[k]],[v for x,v in z[k]]) for k in range(max(z)+1)]
def shift_d(x):
 return polynomial(*[(j,1,d(v)) for j,v in enumerate(x)],*[(j+1,1,D(v)) for j,v in enumerate(x)])
def eq(*terms):
 return not any(polynomial(*terms))

basis_profiles=[]
def basis(tag,count):
 n=16-count
 if tag=='V':
  w=N.vw
  rep=lambda x:N.dual(x)
 else:
  w=O.wfull[:16]
  rep=lambda x:J.lowcols(x)
 ex=cl.radical_masks(n)
 bs=[(0,u,m,e) for e,we in enumerate(w) for u in range(256)
     if u.bit_count()%2==((0 if tag=='V' else 1)-n)%2
     for m in ex.get(tuple(a-b for a,b in zip(L.weights[u],we)),())]
 rows=defaultdict(lambda:defaultdict(F))
 for si,rad in enumerate(cl.pc.label_maps()[:8]):
  g={(a,i):c for i,v in enumerate(rad) for a,c in v.items()}
  mat=rep(g)
  spin=[cl.pc.spinlift(rad,u) for u in range(256)]
  for i,(_,u,m,e) in enumerate(bs):
   for j,c in spin[u].items():rows[si,j,m,e][i]+=c
   for q,c in B.exterior(m,rad).items():rows[si,u,q,e][i]+=c
   for f,c in mat[e].items():rows[si,u,m,f][i]+=c
 rank,ker=cl.exact_kernel(rows,len(bs))
 basis_profiles.append((tag,count,len(bs),rank,len(ker)))
 return [{k:F(v) for k,v in zip(bs,cc) if v} for cc in ker]

def solve(exe):
 (q,c0,c1),(s0,s1,a),(p0,p1)=build(exe)
 Fve=[lin([-2,2],[C_R(q),C_action(s0,'A')]),lin([-2,2],[C_R(q,True),C_action(s1,'A')])]
 Fvs=[lin([-2],[C_R(c0)]),lin([-2,-2,-2],[C_R(c1),C_R(c0,True),C_action(a,'A')]),lin([-2],[C_R(c1,True)])]
 Fxe=[lin([-14,-2],[p0,C_R(s0)]),lin([-14,-2,-2,2],[p1,C_R(s1),C_R(s0,True),C_action(q,'B')]),lin([-2],[C_R(s1,True)])]
 Fxs=[lin([-2,-2],[C_R(a),C_action(c0,'B')]),lin([-2,-2],[C_R(a,True),C_action(c1,'B')])]
 for label,k,fe,fs in [('V',2,Fve,Fvs),('U',1,Fxe,Fxs)]:

  assert not any(shift_d(fe))
  assert eq(*[(i,1,v) for i,v in enumerate(shift_d(fs))],*[(i+k,1,v) for i,v in enumerate(fe)])

 # The h-contracted K has only a spinor-field entry. Check its literal value.
 M=[[sum(h[i]*sum(J.A[i][v].get(s,0)*J.Bret[15-i].get((v,t),0)
                 for v in range(9)) for i in range(16))
     for t in range(16)] for s in range(16)]
 assert M==[[9*(s==t) for t in range(16)] for s in range(16)]
 assert not basis('V',0) and not Fvs[0]
 X=basis('V',2)
 assert len(X)==1
 cs=L.solve([d(x) for x in X],Fvs[1])
 gv=lin(cs,X)
 assert d(gv)==Fvs[1]
 Y=basis('U',1)
 assert len(Y)==1 and not Fxs[0]
 # Choose G_s^V=delta gv, G_s^chi=0, and divide on the parameter equation.
 Gve=lin([1,-1],[D(gv),Fvs[2]])
 Gxe=lin([-1],[Fxs[1]])
 assert shift_d([Gve])==Fve
 assert eq(*[(i,1,v) for i,v in enumerate(shift_d([Gxe]))],
           *[(i,-1,v) for i,v in enumerate(Fxe)])
 assert polynomial((1,1,d(gv)),(2,1,D(gv)),(2,-1,Gve))==Fvs
 assert polynomial((1,-1,Gxe))==Fxs
 return {
  'schema':'p05-full32-cartan-scalar-pair-coherence-v1',
  'spinor_input_receipt_sha256':'95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71',
  'scalar_contraction':'sum over i of h_i times the (i,15-i) pair',
  'contracted_K_on_spinor_fields':-14,
  'closed_defect_coefficients_support':{
      name:[len(v) for v in x] for name,x in
       [('vector_field',Fve),('vector_parameter',Fvs),('spinor_field',Fxe),('spinor_parameter',Fxs)]},
  'ghost_zero_basis_profiles':basis_profiles,
  'G_s_vector_delta_coefficient':[str(c) for c in cs],
  'G_s_spinor_zero':True,
  'second_homotopy_evaluation_support':{'eV':len(Gve),'sV_delta':len(gv),'eChi':len(Gxe)},
  'second_homotopy_evaluation_sha256':{
     name:value_sha(x) for name,x in [('eV',Gve),('sV_delta',gv),('eChi',Gxe)]},
  'all_four_slot_equations_verified':True,
  'scope':'Compact scalar contraction only. No non-scalar pair coherence or off-shell closure conclusion.'
 }


def main():
 with TemporaryDirectory(prefix='p05-cartan-scalar-coherence-') as tmp:
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  exe=str(Path(tmp)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))


if __name__=='__main__':
 main()
