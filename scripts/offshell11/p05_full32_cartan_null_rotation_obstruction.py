#!/usr/bin/env python3
"""Verify the actual nine null rotations on the physical ideal cohomology lift."""
import json,itertools
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_literal_radical_class as L
B=L.B; cl=L.cl; ct=L.ct
OLD=ct.OLD_POINT; PT=ct.POINT; gs=L.gs
tbl=cl.gram.load_gamma()
words={}
for (i,j,r),values in tbl.items():
 if r==2:
  for wd,c in values.items():words.setdefault(wd,{})[31-i,j]=cl.gram.C[i]*c
V=[(w,x) for w,x in sorted(words.items()) if all(i<16<=j for i,j in x)]
assert len(V)==9
profiles=[]
vw=[]
for w,T in V:
 sig=set(tuple(a-b for a,b in zip(cl.gram.W[i],cl.gram.W[j])) for i,j in T)
 t,=sig
 assert t[0]==2
 vw.append(tuple(-x for x in t[1:]))
piv=[min(x) for w,x in V]
def dual(g):
 M={(i+s,j+s):v for (i,j),v in g.items() for s in (0,16)}
 out=[{} for _ in V]
 for j,(w,T) in enumerate(V):
  h=B.bracket(M,T)
  res={}
  for i,(w0,T0) in enumerate(V):
   c=F(h.get(piv[i],0),T0[piv[i]])
   if c:
    out[i][j]=-c
    for k,v in T0.items():res[k]=res.get(k,0)+c*v
  assert B.clean(res)==h
 return out
def ext_acts(ker):
 out=[]
 for c,data in zip(ker,B.stabilizer_actions(gs,ker)):
  M=defaultdict(int)
  for a,g in zip(c,gs):
   for k,v in g.items():M[k]+=a*v
  out.append((*data,dual(M)))
 return out
def ac(data,u,m,e):
 rad,spin,sa,sr,E=data
 for v,c in spin[u].items():yield (v,m,e),int(c)
 for q,c in B.exterior(m,rad).items():yield (u,q,e),2*c
 for q,c in E[e].items():yield (u,m,q),2*c
def panel(j,r,point,data,DIM,generic,count=2):
 a=j-r
 n=16-count+r
 ex=cl.radical_masks(n)
 support=[[i for i,v in point if (i<16)==bool(ra)] for ra in (0,1)]
 ww={cl.sum_weight(A+B) for A in itertools.combinations_with_replacement(support[0],a)
      for B in itertools.combinations_with_replacement(support[1],r)}
 basis=sorted({(u,m,e) for e in range(9) for u in range(256) if u.bit_count()%2==(j-n)%2
        for w in ww for m in ex.get(tuple(x+y-z for x,y,z in zip(w,L.weights[u],vw[e])),())})
 rows=defaultdict(lambda:defaultdict(int))
 for s,c in enumerate(data):
  k=2*(a*c[2]+r*c[3])
  for l,(u,m,e) in enumerate(basis):
   for q,z in ac(c,u,m,e):rows[s,*q][l]+=z
   if k:rows[s,u,m,e][l]+=k
 rows={k:B.clean(v) for k,v in rows.items() if B.clean(v)}
 free,ms=B.modular_kernel(len(basis),rows)
 vals=[{i:B.small_lift(c) for i,c in mv.items()} for mv in ms]
 assert all(not sum(c*v.get(i,0) for i,c in rr.items()) for v in vals for rr in rows.values())
 enc=[{basis[i]:c for i,c in v.items()} for v in vals]
 profile=dict(ghost=j,radical_lambda_degree=r,weight_space=len(basis),stabilizer_nullity=len(enc),exact_dimension=DIM,root_cuts=[])
 profiles.append(profile)
 if generic:
  for g,(rad,spin) in L.products:
   if len(enc)==DIM:break
   deg=a*any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16))+r*any(sum(g.get((i,j),0) for j in (0,7)) for i in range(16))
   if not deg:continue
   dat=(rad,spin,0,0,dual(g))
   @lru_cache(None)
   def act(key):return tuple(ac(dat,*key))
   roots=defaultdict(dict)
   for k,v in enumerate(enc):
    for _ in range(deg+1):
     o=defaultdict(F)
     for h,c in v.items():
      for h1,z in act(h):o[h1]+=c*z
     v=B.clean(o)
    for h,c in v.items():roots[h][k]=c
   rank,ker=cl.exact_kernel(roots,len(enc))
   if rank:
    enc=[L.lin(v,enc) for v in ker]
    profile['root_cuts'].append(len(enc))
 assert len(enc)==DIM
 return [{(r,*k):v for k,v in x.items()} for x in enc]
def mixed(const_pt,T):
 rows={}
 tar={i:sum(c*v for (j,k),v in T.items() for l,c in const_pt if j==i and k==l) for i in range(32)}
 for i in range(32):
  c={}
  for k,g in enumerate(gs):
   v=sum(a*g.get((i%16,j%16),0) for j,a in const_pt if j//16==i//16)
   if v:c[k]=v
  if i in dict(const_pt):c[36+(i<16)]=dict(const_pt)[i]
  if tar[i]:c[38]=-tar[i]
  rows[i]=c
 nr,ker=cl.exact_kernel(rows,39)
 s=next(z for z in ker if z[-1])
 ss=[F(x,s[-1]) for x in s[:-1]]
 return ss
def rotate(ghost,x,point):
 out=defaultdict(F)
 h=cl.pc.metric_signs()
 for e,(word,T) in enumerate(V):
  ss=mixed(point,T)
  M=defaultdict(F)
  for a,g in zip(ss,gs):
   for k,v in g.items():M[k]+=a*v
  cols=[{i:c for (i,j),c in M.items() if j==k and c} for k in range(16)]
  spin=[cl.pc.spinlift(cols,u) for u in range(256)]
  for (r,u,m),v in x.items():
   if r:
    for w,c in spin[u].items():out[r-1,w,m,e]+=c*v
    for q,c in B.exterior(m,cols).items():out[r-1,u,q,e]+=c*v
    out[r-1,u,m,e]+=((ghost-r)*ss[36]+r*ss[37])*v
   for (j,i),c in T.items():
    if j in m:continue
    q=(j,)+m
    for w,s in cl.pc.g(15-(i-16),u).items():
     out[r,w,tuple(sorted(q)),e]-=F(c*h[i-16]*s,2)*v*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
def spec(j,x):
 out={}
 for (r,u,m,e),v in x.items():
  weight=tuple(a-b+c for a,b,c in zip(cl.sum_weight(m),L.weights[u],vw[e]))
  power=ct.dot(ct.ETA,weight)+2*(j-r)+4*r
  assert power>=0
  if not power:out[r,u,m,e]=v
 return out


def operator_checks():
    gamma_k = {(31-i,j):cl.gram.C[i]*ds[1,] for (i,j,r),ds in tbl.items()
               if r==1 and (1,) in ds}
    kinetic = {(i-16,j-16):ds[1,] for (i,j,r),ds in tbl.items()
               if r==1 and (1,) in ds}
    h = cl.pc.metric_signs()
    assert kinetic == {(i,15-i):-2*h[i] for i in range(16)}
    assert all(i<16<=j for i,j in gamma_k)
    for word,T in V:
        assert not B.bracket(T,gamma_k)
        weights = {tuple(a-b for a,b in zip(cl.gram.W[i],cl.gram.W[j])) for i,j in T}
        weight, = weights
        assert weight[0]==2
        for word2,T2 in V:
            assert not B.bracket(T,T2)
        for l in range(16):
            # {theta_i,D_l}={theta_i,S_l}=delta_il, and R anticommutes
            # with D_l and S_l. Compute the right-Clifford scalar bracket
            # [-(1/2) h^{ik}D_k R_j,D_l] = -delta_il R_j.
            raw = {j:-c for (j,i),c in T.items() if i==l+16}
            corr = defaultdict(F)
            for (j,i),c in T.items():
                k = 15-(i-16)
                D_kl = -2*h[k] if k+l==15 else 0
                corr[j] += F(c*h[i-16]*D_kl,2)
            assert B.clean(corr)==raw
    return len(V)*16

def main():
    assert sha256(ct.ARCHIVE.read_bytes()).hexdigest()==ct.ARCHIVE_SHA
    assert sha256(L.FIXED.read_bytes()).hexdigest()==L.FIXED_SHA
    nchecks=operator_checks()
    J=json.loads(ct.ARCHIVE.read_bytes()); FIXED=json.loads(L.FIXED.read_bytes())['reconstruction']
    XX=[L.clean_x(x) for r in range(4) for x in L.coeff_eq(3,r,False)]
    keys=[(r,u,tuple(m)) for r,u,m in J['probes']]
    X=L.lin(L.solve(XX,{k:F(v) for k,v in zip(keys,FIXED['reference_field']) if F(v)},keys),XX)
    radical_bytes=(L.P05/'p05_full32_cartan_literal_radical_class-20261203.json').read_bytes()
    RAD_SHA='6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca'
    assert sha256(radical_bytes).hexdigest()==RAD_SHA
    rec=json.loads(radical_bytes)
    AV=[{(r,u,tuple(m)):F(z) for r,u,m,z in x} for x in J['gauge_evaluation_basis']]
    BV=[L.spec(2,v) for v in AV]
    b=L.lin(map(F,rec['b_coefficients_in_transported_archived_gauge_basis']),BV)
    assert ct.diff(b,PT)==L.spec(3,X)
    assert not ct.diff(X,OLD)
    assert B.rank(B.matrix([*[ct.diff(x,OLD) for x in AV],X]),17)==13
    NX=rotate(3,X,OLD)
    assert NX and not L.d(NX,OLD),('dNX',len(L.d(NX,OLD)))
    import runpy,io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):
     C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
    def multA(j,r):
     return C['sing'](C['grav'](j,r),C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],2-r,True)),C['Counter'](C['V'])))
    def multB(j,r):
     rem=C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],2-r,True)),C['Counter'](C['V']))
     q=min(r,j-r)
     return sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](q-i)),tuple(j+2*(k<i) for k in range(4))) for i in range(q+1))
    assert [multA(2,r) for r in range(3)]==[13,10,2]
    B_dims=[sum(multB(j,r) for r in range(min(j,2)+1)) for j in range(5)]
    assert B_dims==[1,9,15,6,0]
    acts=ext_acts(L.ks)
    WV=[v for r in range(3) for v in panel(2,r,OLD,acts,multA(2,r),True)]
    co=L.solve([L.d(w,OLD) for w in WV],NX); w=L.lin(co,WV)
    assert L.d(w,OLD)==NX

    piX=L.spec(3,X)
    piNX=spec(3,NX)
    assert piNX==rotate(3,piX,PT)
    Nb=rotate(2,b,PT)
    assert L.d(Nb,PT)==piNX
    Z=L.lin([1,-1],[spec(2,w),Nb])
    assert Z and not L.d(Z,PT)
    DV=[L.d(v,PT) for r in range(2) for v in panel(1,r,PT,
        ext_acts(B.stabilizer(gs,PT if r else PT[1:])[1]),multB(1,r),False)]
    assert all(not L.d(v,PT) for v in DV)
    rows=B.matrix(DV)
    aug=B.matrix([*DV,Z])
    rr=B.rank(rows,len(DV))
    rz=B.rank(aug,len(DV)+1)
    assert (rr,rz)==(8,9)
    minor=B.rank_minor(aug,len(DV)+1,9)
    assert minor["columns"][-1]==len(DV)
    print(json.dumps({
        'schema':'p05-full32-cartan-null-rotation-obstruction-v1',
        'radical_result_sha256':RAD_SHA,'archived_physical_sha256':L.FIXED_SHA,
        'gravity_point':OLD,'cartan_point':PT,
        'nilpotent_clifford_words':[w for w,T in V],
        'vector_dual_compact_weights':vw,
        'signed_right_clifford_commutators_verified':nchecks,
        'radical_count_shift':-1,'grassmann_and_lambda_boost_shift':2,
        'Cartan_vector_cochains':B_dims,'global_gravity_ghost_two_vector_bidegrees':[13,10,2],
        'stabilizer_and_root_profiles':profiles,
        'support_NX':len(NX),'support_w':len(w),'support_z':len(Z),
        'gravity_w_coefficients':[str(x) for x in co],
        'verified_dN_commutes_on_b':True,
        'verified_N_restriction_commutes_on_X':True,
        'verified_gravity_dw_equals_NX':True,'verified_Cartan_dz_zero':True,
        'd1_rank':rr,'d1_adjoined_literal_z_rank':rz,
        'literal_obstruction_minor':minor
    },indent=2))


if __name__=="__main__":
    main()
