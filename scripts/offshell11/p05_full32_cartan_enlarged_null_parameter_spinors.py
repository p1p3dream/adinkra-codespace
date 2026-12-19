#!/usr/bin/env python3
"""Null rotation of the two literal enlarged-readout spinor parameters."""
import json,shutil,subprocess
from pathlib import Path
from collections import defaultdict
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from functools import lru_cache
from tempfile import TemporaryDirectory

import p05_full32_cartan_scalar_spinor_charge_gate as G
import p05_full32_cartan_omega_trace_length_one as V

S,Q,A,B,L,cl,PT=G.S,G.Q,G.A,G.S.B,G.S.L,G.cl,G.S.PT
T=V.T;O=T.O;N=O.N
lin=L.lin
TR='350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001'
SP='95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71'
SC='a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0'

def standard():
 js={w:i for i,w in enumerate(S.W)}
 ss=[js[w] for w in O.wfull[:16]]
 assert len(set(ss))==16
 scale={0:F(1)};work=[0]
 for i in work:
  for g in O.simple:
   R=O.spec_mat(g)
   for j,c in R[i].items():
    if j not in scale:
     scale[j]=scale[i]*g[ss[j],ss[i]]/c
     work.append(j)
 assert len(scale)==16
 for g in O.simple:
  R=O.spec_mat(g)
  for i,row in enumerate(R[:16]):
   assert {ss[j]:c*scale[j] for j,c in row.items()}=={
    k:v*scale[i] for (k,l),v in g.items() if l==ss[i] and v}
 inv={j:i for i,j in enumerate(ss)}
 return ss,scale,inv

def bind(exe):
 old=A.read('omega_trace_length_one',TR)
 r=A.read('rotation_gauge_second_order',T.A.SECOND)
 U=[v for a,k in enumerate((20,25,8)) for v in T.N.panel(
      2,a,PT,T.S.groups[0 if a==1 else (a and 2 or 1)],k,False,count=4)]
 uv=lin(map(F,r['first_order']['particular_coefficients']),U)
 z=T.S.Z
 Cv=[v for a in range(2) for v in T.basis(1,a,exe)]
 av=V.trace(lin(map(F,old['first_cleanup_coefficients_before_trace_projection']),Cv))
 pv=lin([1,-1,-1],[T.D(av),V.trace(T.both(uv,False)),V.trace(T.both(z,True))])
 assert T.A.digest(pv)==old['primitive_evaluation_sha256'][0]
 siga,us,omega,_=Q.bind()
 C,_=S.panel(1,0,0,S.W,S.groups(B.compact_lie(),lambda z:z),1,exe,spinor=True)
 rr=A.read('scalar_partner_second_radical',G.T.PREV)['spinor_length_one']
 a=lin(map(F,rr['cleanup_coefficients']),C)
 ps=lin([1,-1,-1],[G.zn(a),Q.radical(us),S.R1(siga)])
 assert A.digest(ps)==rr['primitive_sha256'][0]
 ss,scale,inv=standard()
 pv={(r,u,m,ss[e]):c*scale[e] for (r,u,m,e),c in pv.items()}
 assert not G.zd(pv) and not G.zd(ps)
 return pv,ps,ss,scale,inv

def rotate(x,spin,ghost=2):
 out=defaultdict(F)
 h=cl.pc.metric_signs()
 for a,(word,X) in enumerate(N.V):
  ss=N.mixed(PT,X)
  M=defaultdict(F)
  for c,g in zip(ss,N.gs):
   for k,v in g.items():M[k]+=c*v
  cols=[{i:c for (i,j),c in M.items() if j==k and c} for k in range(16)]
  sp=[cl.pc.spinlift(cols,u) for u in range(256)]
  spec=cols if spin else N.dual(M)
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,cols).items())
  for (r,u,m,b),v in x.items():
   if r:
    for k,c in sp[u].items():out[r-1,k,m,a,b]+=c*v
    for n,c in ext(m):out[r-1,u,n,a,b]+=c*v
    for k,c in spec[b].items():out[r-1,u,m,a,k]+=c*v
    out[r-1,u,m,a,b]+=((ghost-r)*ss[36]+r*ss[37])*v
   for (j,i),c in X.items():
    if j in m:continue
    n=(j,)+m
    for w,d in cl.pc.g(31-i,u).items():
     out[r,w,tuple(sorted(n)),a,b]-=F(c*h[i-16]*d,2)*v*cl.pc.sign(n)*(-1)**u.bit_count()
 return B.clean(out)

def split(x):
 z=defaultdict(F)
 for (r,u,m,a,b),v in x.items():
  for e,c in O.bylabel[a,b].items():z[r,u,m,e]+=c*v
 return B.clean(z)

def groups(lo,hi):
 out=[]
 for p in (PT,PT[1:],PT[:1]):
  tangent,K=B.stabilizer(N.gs,p)
  assert tangent==(16 if p==PT else 11)
  acc=[]
  for k,values in zip(K,B.stabilizer_actions(N.gs,K)):
   M=defaultdict(F)
   for c,g in zip(k,N.gs):
    for v,d in g.items():M[v]+=c*d
   rep=O.spec_mat(M)
   assert all(lo<=i<hi for q in rep[lo:hi] for i in q)
   acc.append((*values,[{j-lo:c for j,c in q.items()} for q in rep[lo:hi]]))
  out.append(acc)
 return out

def screen(exe,count,typ,targ,allowed):
 lo,hi=(0,16) if typ==16 else (16,144)
 Z={(r,u,m,e-lo):c for (r,u,m,e),c in targ.items() if lo<=e<hi}
 assert not G.zd(Z)
 C=S.C
 U=C['Counter'](C['U']); W=C['Counter'](C['V'])
 R=U if typ==16 else C['tensor'](U,W)-U
 d=[C['mult'](C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],count-r,True)),R),
                     (1,1,1,1)) for r in range(2)]
 g=groups(lo,hi)
 w=O.wfull[lo:hi]
 X=[]; profiles=[]
 for r,k in enumerate(d):
  z,profile=S.panel(1,r,count,w,g,k,exe,spinor=True);X+=z;profiles.append(profile)
 Y=[G.zd(x) for x in X]
 W=Y+([allowed] if allowed is not None else [])
 rows=B.matrix([*W,Z])
 rk=B.rank(rows,len(W)+1)
 r0=B.rank(B.matrix(Y),len(Y))
 r1=B.rank(B.matrix(W),len(W))
 S.note('null screen',count,typ,len(Z), r0,r1,rk)
 ans={'type':typ,'count':count,'literal_support':len(Z),'literal_sha256':A.digest(Z),
      'genuine_source_profiles':profiles,'exact_ranks':[r0,r1,rk]}
 if r1==rk:
  c=L.solve(W,Z)
  if allowed is not None:ans['coefficient_in_allowed_ps']=str(c[-1])
  prim=lin(c,X)
  assert lin([1,c[-1] if allowed else 0],[G.zd(prim),allowed or {}])==Z
  ans.update(primitive_support=len(prim),primitive_sha256=A.digest(prim),
             primitive_coefficients=list(map(str,c[:len(X)])),compatible=True)
 else:
  ans.update(compatible=False,augmented_minor=B.rank_minor(S.Q.K2.pivot_rows(rows),len(W)+1,rk))
 return ans

def universal(ss,scale):
 v=A.read('spinor_input_homotopies',SP)
 assert A.read('scalar_spinor_charge_gate',SC)['symmetric_d_b_equals_R_sym_p_plus_h_t']
 BB=[{(a,s):F(c)*scale[s] for a,s,c in row} for row in v['B_i_matrix_sparse']]
 h=cl.pc.metric_signs()
 rot=0; out=[defaultdict(F),defaultdict(F)]
 for a,(word,T0) in enumerate(N.V):
  for (mu,j),c in T0.items():
   i=j-16;k=15-i;f=-F(c*h[i],2)
   for (v,s),x in BB[mu].items():out[0][a,k,v,ss[s]]+=f*x
   out[1][a,k,15-mu]+=f*h[mu]
  rot+=1
 assert rot==9
 support=[len(B.clean(x)) for x in out]
 assert min(support)>0
 return dict(support=support,formula='plus (1/2) T_mu_i h^ik S_k f(q_mu s), modulo boundaries; q_mu s = -B_mu s_V or -h_mu_j s_s',
             in_allowed_readout=True,coefficient_sha256=[A.digest(B.clean(x)) for x in out])

def solve(exe):
 pv,ps,ss,scale,inv=bind(exe)
 # Independently check the same operator including spectator rotation in the z -> sigma normalization.
 z=T.S.Z
 y=rotate(z,False)
 h,ih=Q.A.Q.metric()
 sc=defaultdict(F)
 for (r,u,m,a,b),v in y.items():sc[r,u,m]+=h.get(9*a+b,0)*v
 sig,*_=Q.bind()
 assert B.clean(sc)==sig
 ans=[]
 for name,x,count in [('vector_spinor',pv,2),('scalar_spinor',ps,1)]:
  Z=split(rotate(x,True))
  for typ in (16,128):
   allowed={(r,u,m,inv[e]):c/scale[inv[e]] for (r,u,m,e),c in ps.items()} if count==2 and typ==16 else None
   ans.append({'input':name,**screen(exe,count,typ,Z,allowed)})
 return {'schema':'p05-full32-cartan-enlarged-null-parameter-spinors-v1',
    'vector_spinor_input_receipt':TR,'scalar_spinor_input_receipt':G.T.PREV,
    'z_rotation_trace_reproduces_literal_sigma':True,
    'standard_spinor_identification':[(i,j,str(scale[i])) for i,j in enumerate(ss)],
    'universal_active_term':universal(ss,scale),
    'screens':ans,'scope':'Test of the selected enlarged null parameter readout, not a global descent theorem.'}

def main():
 with TemporaryDirectory(prefix='p05-enlarged-null-param-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))

if __name__=='__main__':main()
