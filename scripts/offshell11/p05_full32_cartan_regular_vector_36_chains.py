#!/usr/bin/env python3
"""Two regular vector/36 chain maps after normal-coordinate transport."""
import argparse,json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_regular_lorentz_operator_gate as R0

LL=R0.X;W=LL.W
T,S,A,B,L,N,cl,PT=LL.T,LL.S,LL.A,LL.B,LL.L,LL.N,LL.cl,LL.PT
P=LL.P;K=W.K;lin=L.lin
D=W.D;d0=W.d0;h=W.h
GATE='d34a5b4e599519ac77aa8c4c205fb76cd431f76d2679fffec36270fe18b790f6'
LORE='9a45f5932aea94f4280e7f4c97c96e070d1f8d5d9c04a1ff543f89061719c051'

def action(exe,ghost,coeff,act,normal):
 out=defaultdict(F)
 dim=len(act([{} for i in range(16)]))
 for a,(word,T0) in enumerate(N.V):
  U={(47-j,15-i):-h[j-16]*h[i]*c for (i,j),c in T0.items()} if normal else T0
  ss=N.mixed(PT,U)
  M=defaultdict(F)
  for c,g in zip(ss,N.gs):
   for k,v in g.items():M[k]+=c*v
  cols=[{i:c for (i,j),c in M.items() if j==k and c} for k in range(16)]
  spin=[cl.pc.spinlift(cols,u) for u in range(256)]
  spec=act(cols)
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,cols).items())
  sa=defaultdict(list)
  for (mu,i),c in T0.items():sa[mu].append((31-i,F(-c*h[i-16],2)))
  for (r,u,m,b),v in coeff.items():
   if (ghost-r if normal else r):
    z=r+1 if normal else r-1
    for k,c in spin[u].items():out[z,k,m,dim*a+b]+=c*v
    for n,c in ext(m):out[z,u,n,dim*a+b]+=c*v
    for k,c in spec[b].items():out[z,u,m,dim*a+k]+=c*v
    out[z,u,m,dim*a+b]+=((ghost-r)*ss[36]+r*ss[37])*v
   for mu,rows in sa.items():
    for k,n,sg in R0.radical_term(mu,'normal' if normal else 'wedge',u,m):
     for j,c in rows:
      for f,x in cl.pc.g(j,u).items():out[r,f,n,dim*a+b]+=c*x*sg*v
 assert not any(isinstance(x,float) for x in out.values())
 return B.clean(out)

def inputs(exe,ws,act):
 rr=A.read('rotation_gauge_second_order',P.T.A.SECOND)
 old=A.read('changed_vector_complex',P.V.CHANGED_SHA)
 z=P.T.S.Z
 X=[v for r,k in enumerate((20,25,8)) for v in N.panel(
      2,r,PT,P.T.S.groups[0 if r==1 else (r and 2 or 1)],k,False,count=4)]
 u=lin(map(F,rr['first_order']['particular_coefficients']),X)
 omv=D(u)
 assert A.digest(omv)==old['evaluation_sha256']['omega']
 assert lin([1,1],[d0(u),D(z)])=={} and not d0(z) and not D(omv)
 beta=W.read_beta()
 gs=S.groups(N.gs,act)
 v=LL.v_input(exe,ws,gs)
 X,_=K.panel(exe,2,5,ws,gs);n=len(X)
 b=lin(map(F,beta['coefficients']),[X[j] if j<n else {} for j in beta['selected_columns']])
 assert A.digest(b)==beta['T_sha256'][1]
 om0=lin([1,1],[D(v),d0(b)]);om1=D(b)
 assert [A.digest(x) for x in (om0,om1)]==beta['Omega_sha256']
 assert not d0(v)
 return z,u,omv,v,b,om0,om1

def check_chain(Z,Y,k):
 DofZ=[d0(Z[0]),lin([1,1],[D(Z[0]),d0(Z[1])]),
       lin([1,1],[D(Z[1]),d0(Z[2])]),D(Z[2])]
 rr=[{} for i in range(k)]+Y
 while len(rr)<4:rr.append({})
 assert len(rr)==4
 assert DofZ==rr,[(i,len(lin([1,-1],[a,b]))) for i,(a,b) in enumerate(zip(DofZ,rr))]
 return [len(x) for x in DofZ]

def forward(exe,data,ws,act,down):
 z,u,omv,v,b,om0,om1=data
 _,a9,_=T.representation(9)
 def J(g,x,n):return down(action(exe,g,x,a9,n))
 Z=[J(2,z,False),lin([1,1,-1],[J(2,z,True),J(2,u,False),v]),lin([1,-1],[J(2,u,True),b])]
 Y=[lin([1,-1],[J(3,omv,False),om0]),lin([1,-1],[J(3,omv,True),om1])]
 assert not Y[0]
 ch=check_chain(Z,Y,2)
 # Bind the old literal null primitive without replaying its rank proof.
 lon=K.Q.A.Q
 old=A.read('null_lorentz_parameter_screen',K.Q.A.LOR_SHA)
 zz=next(x for x in old['results'] if x['isotype']==36)
 C=[v for r in range(2) for v in lon.param_basis(r)]
 G,I=lon.metric()
 basis=[down(lon.project(x,G,I)[2]) for x in C]
 h0=lin(map(F,zz['exact_primitive_coefficients']),basis)
 assert d0(h0)==Z[0]
 want=lin([1,-1],[Z[1],D(h0)])
 assert not d0(want)
 gs=S.groups(N.gs,act);C1,_=K.panel(exe,1,3,ws,gs)
 y=[d0(x) for x in C1];rows=B.matrix([*y,want])
 pick=S.modpiv(rows)
 assert not any(i==len(y) for _,i,_ in pick)
 r=[k for k,_,_ in pick];idx=[j for _,j,_ in pick]
 c=L.solve([y[j] for j in idx],want,r)
 h1=lin(c,[C1[j] for j in idx]);assert d0(h1)==want
 q=lin([1,-1],[Z[2],D(h1)])
 assert [d0(q),D(q)]==Y
 assert [d0(h0),lin([1,1],[D(h0),d0(h1)]),lin([1,1],[D(h1),q])]==Z
 return {'map':'vector_to_36','relative_parameter_factor':'delta','relative_field_factor':'1',
  'Z_support':[len(x) for x in Z],'Y_support':[len(x) for x in Y],'dZ_support':ch,
  'b_support':[len(h0),len(h1)],'b_sha256':[A.digest(x) for x in (h0,h1)],
  'b1_source_columns':idx,'b1_coefficients':list(map(str,c)),
  'q_support':len(q),'q_sha256':A.digest(q),
  'verified_dq_equals_Y_coefficients':[0,1],'verified_Z_minus_db_equals_delta_squared_q_coefficients':[0,1,2]}

def reverse(exe,data,ws,act,down36):
 z,u,omv,v,b,om0,om1=data
 ps=LL.project(act)
 ww,ar,down=LL.reduce(9,ps[9],ws,act)
 gs=S.groups(N.gs,ar)
 def J(g,x,n):return down(action(exe,g,x,act,n))
 def I(x):return down(LL.injection(x,down36))
 Z=[lin([1,64],[J(2,v,False),I(z)]),
    lin([1,1,64],[J(2,v,True),J(2,b,False),I(u)]),J(2,b,True)]
 Y=[J(3,om0,False),lin([1,1,64],[J(3,om0,True),J(3,om1,False),I(omv)]),J(3,om1,True)]
 ch=check_chain(Z,Y,1)
 old=A.read('new_36_null_lorentz',LORE)
 src=next(x for x in old['parameter_channels'] if x['type']==9)
 assert src['allowed_vector_coefficient']=='-64'
 basis=[]
 for i,d in enumerate(LL.equiv_dimensions(9)):
  X,row=S.panel(1,i,2,ww,gs,d,exe)
  assert row==src['incoming_profiles'][i]
  basis+=X
 h0=lin(map(F,src['coefficients']),[basis[i] if i<len(basis) else {} for i in src['source_columns']])
 assert A.digest(h0)==src['primitive_sha256'] and d0(h0)==Z[0]
 q0=lin([1,-1],[Z[1],D(h0)]);q1=Z[2]
 assert [d0(q0),lin([1,1],[D(q0),d0(q1)]),D(q1)]==Y
 assert [d0(h0),lin([1,1],[D(h0),q0]),q1]==Z
 return {'map':'36_to_vector','relative_parameter_factor':'-64 iota','relative_field_factor':'-64 delta iota',
  'Z_support':[len(x) for x in Z],'Y_support':[len(x) for x in Y],'dZ_support':ch,
  'b_support':len(h0),'b_sha256':A.digest(h0),'q_support':[len(q0),len(q1)],
  'q_sha256':[A.digest(q0),A.digest(q1)],'verified_dq_equals_Y_coefficients':[0,1,2],
  'verified_Z_minus_db_equals_delta_q_coefficients':[0,1,2]}

def main():
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',type=Path);a=p.parse_args()
 gate=A.read('regular_lorentz_operator_gate',GATE)
 assert gate['normalized_operator_commutes_with_literal_d_coefficientwise']
 assert gate['physical_parameter_transport']=='t_phys=-2 delta_red'
 with TemporaryDirectory(prefix='p05-vector-36-regular-') as dd:
  exe=str(Path(dd)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  ws,act,down=T.representation(36)
  data=inputs(exe,ws,act)
  current=[]
  for fn in (forward,reverse):
   v=fn(exe,data,ws,act,down);current.append(v)
   S.note(v['map'],v['Z_support'],v['Y_support'])
   if a.checkpoint:a.checkpoint.write_text(json.dumps(current,indent=2)+'\n')
  print(json.dumps({'schema':'p05-full32-cartan-regular-vector-36-chains-v1',
     'operator_receipt_sha256':GATE,'normal_coordinate_transport':gate['physical_parameter_transport'],
     'chain_maps':current,'scope':'Two specified projections on the pinned regular trait only.'},indent=2))
if __name__=='__main__':main()
