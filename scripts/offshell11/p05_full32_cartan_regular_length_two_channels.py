#!/usr/bin/env python3
"""Remaining even length-two Lorentz chain projections in the transported convention."""
import argparse,json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_regular_vector_36_chains as E

T,S,A,B,L,N,cl,PT=E.T,E.S,E.A,E.B,E.L,E.N,E.cl,E.PT
K,Q,P=E.K,E.LL.Q,E.P
lin=E.lin;D=E.D;d0=E.d0
OLD='de38dbe90e9976d80794d63e7db4c66154ab0addf9fd75ca637d0c231896ebff'

def actual():
 r=A.read('rotation_gauge_second_order',P.T.A.SECOND)
 old=A.read('changed_vector_complex',P.V.CHANGED_SHA)
 z=P.T.S.Z
 X=[v for a,n in enumerate((20,25,8)) for v in N.panel(
   2,a,PT,P.T.S.groups[0 if a==1 else (a and 2 or 1)],n,False,count=4)]
 u=lin(map(F,r['first_order']['particular_coefficients']),X);wv=D(u)
 assert A.digest(wv)==old['evaluation_sha256']['omega']
 sig,us,w,_=Q.bind()
 sc=[{(r,u,m,0):v for (r,u,m),v in x.items()} for x in (sig,us,w)]
 assert not d0(z) and not d0(sc[0])
 assert not lin([1,1],[d0(u),D(z)])
 assert not lin([1,1],[d0(sc[1]),D(sc[0])])
 assert D(sc[1])==sc[2]
 return [z,u,wv],sc

def source(exe,typ,count,ws,act):
 g=S.groups(N.gs,act)
 if count==0:
  C=T.C;dims=[C['mult'](C['tensor'](C['spin'],T.covs(typ)),(1,1,1,1))]
 else:dims=T.dims(1,count,typ)
 X=[];pr=[]
 for r,k in enumerate(dims):
  if not k:continue
  x,row=S.panel(1,r,count,ws,g,k,exe)
  X+=x;pr.append(row)
 return X,pr

def rational_span(cols,target):
 rt,_,_,_=K.exact_kernel(cols)
 rows=B.matrix([*cols,target])
 pick=S.modpiv(rows)
 p0=sum(i<len(cols) for _,i,_ in pick)
 p1=len(pick)
 if p1>rt:
  return None,{'included':False,'characteristic_zero_incoming_rank':rt,
    'good_prime_augmented_minor':S.minor(rows,pick)}
 assert p0==rt and p1==rt
 jj=[i for _,i,_ in pick];kk=[r for r,_,_ in pick]
 sol=L.solve([cols[i] for i in jj],target,kk) if jj else []
 assert lin(sol,[cols[i] for i in jj])==target
 c=[F(0)]*len(cols)
 for j,a in zip(jj,sol):c[j]=a
 return c,{'included':True,'characteristic_zero_incoming_rank':rt}

def fit(exe,tag,typ,count,Z,Y,v=None):
 z,u,w=v if v is not None else (None,None,None)
 ws,act,down=T.representation(typ)
 X,p0=source(exe,typ,count,ws,act)
 X1,p1=source(exe,typ,count+2,ws,act)
 C0=[d0(x) for x in X]
 a,res=rational_span(C0,Z[0])
 out={'projection':tag,'ghost_one_profiles':[p0,p1],'degree_zero_cleanup':res,
      'literal_Z0_sha256':A.digest(Z[0])}
 if a is None:return out
 h0=lin(a,X);assert d0(h0)==Z[0]
 rank,F0,pp,m0=K.exact_kernel(C0)
 Fco=[lin(t,X) for t in F0]
 assert all(not d0(x) for x in Fco)
 target=lin([1,-1],[Z[1],D(h0)])
 assert not d0(target)
 V=[d0(x) for x in X1]+[D(x) for x in Fco]+([z] if z is not None else [])
 cf,norm=rational_span(V,target)
 out.update(full_first_primitive_freedom_dimension=len(F0),
            first_primitive_freedom_in_basis=[list(map(str,c)) for c in F0],
            first_normal_cleanup=norm)
 if cf is None:return out
 h0=lin([1,*cf[len(X1):len(X1)+len(Fco)]],[h0,*Fco])
 h1=lin(cf[:len(X1)],X1)
 assert d0(h0)==Z[0]
 k=cf[-1] if z is not None else F(0)
 if z is not None:
  Z=[Z[0],lin([1,-k],[Z[1],z]),lin([1,-k],[Z[2],u])]
  Y=[Y[0],lin([1,-k],[Y[1],w])]
 assert lin([1,1],[D(h0),d0(h1)])==Z[1]
 q=lin([1,-1],[Z[2],D(h1)])
 assert [d0(q),D(q)]==Y
 assert [d0(h0),lin([1,1],[D(h0),d0(h1)]),lin([1,1],[D(h1),q])]==Z
 receipt=E.check_chain(Z,Y,2)
 out.update(passes=True,kappa=str(k) if z is not None else None,
   Z_support=[len(v) for v in Z],Y_support=[len(v) for v in Y],
   b_support=[len(h0),len(h1)],b_sha256=[A.digest(h0),A.digest(h1)],
   b0_initial_coefficients=list(map(str,a)),
   b0_freedom_b1_and_kappa_coefficients=list(map(str,cf)),
   q_support=len(q),q_sha256=A.digest(q),
   verified_Z_minus_db_equals_delta_squared_q_coefficients=[0,1,2],
   verified_dq_equals_Y_coefficients=[0,1],dZ_support=receipt)
 S.note(tag,'passed','kappa',k,'freedom',len(F0))
 return out

def package(exe,checkpoint,resume):
 q=A.read('regular_vector_36_chains',OLD)
 assert q['normal_coordinate_transport']=='t_phys=-2 delta_red'
 v,s=actual()
 _,actV,_=T.representation(9)
 act1=lambda rad:[{}]
 G,I=Q.A.Q.metric()
 def raw(x):
  p=defaultdict(F)
  for (r,u,m,e),v in x.items():p[r,u,m,0]+=G.get(e,0)*v
  return B.clean(p)
 def pol(x,act,pr):
  a,b,c=x
  N=lambda g,x,n:pr(E.action(exe,g,x,act,n))
  return [N(2,a,False),lin([1,1],[N(2,a,True),N(2,b,False)]),N(2,b,True)], [N(3,c,False),N(3,c,True)]
 out=json.loads(checkpoint.read_text()) if resume else []
 # Keep certified earlier channels; a restart of a later channel does not rerun them.
 tags=['vector_to_scalar_raw_trace','vector_to_44','scalar_to_vector']
 assert [x['projection'] for x in out]==tags[:len(out)]
 for tag in tags[len(out):]:
  if tag==tags[0]:
   Z,Y=pol(v,actV,raw)
   assert Z[0]==s[0]
   Z=[lin([1,-1],[Z[0],s[0]]),lin([1,-1],[Z[1],s[1]]),Z[2]]
   Y=[lin([1,-1],[Y[0],s[2]]),Y[1]]
   out.append(fit(exe,tag,1,1,Z,Y))
  elif tag==tags[1]:
   _,_,st=T.representation(44)
   Z,Y=pol(v,actV,st)
   out.append(fit(exe,tag,44,1,Z,Y))
  else:
   Z,Y=pol(s,act1,lambda z:z)
   out.append(fit(exe,tag,9,0,Z,Y,v))
  if checkpoint:checkpoint.write_text(json.dumps(out,indent=2)+'\n')
 return {'schema':'p05-full32-cartan-regular-length-two-channels-v1',
   'transported_operator_sha256':E.GATE,'prior_vector_36_chain_sha256':OLD,
   'results':out,'scope':'These three projections, with all leading-primitive freedom retained; no other channel or Lie bracket claim.'}

def main():
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',type=Path);p.add_argument('--resume',action='store_true');a=p.parse_args()
 with TemporaryDirectory(prefix='p05-length-two-channels-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(package(exe,a.checkpoint,a.resume),indent=2))
if __name__=='__main__':main()
