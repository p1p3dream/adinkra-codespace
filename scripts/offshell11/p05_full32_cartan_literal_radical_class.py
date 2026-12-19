#!/usr/bin/env python3
"""Test the literal radical connecting cycle of the physical null ideal lift."""
import itertools,json,runpy
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import p05_full32_cartan_count2_spinor_cohomology as S
B=S.base;cl=B.cl;ct=B.ct
P=B.P
OLD=ct.OLD_POINT
gs=B.compact_lie()
ts,ks=B.stabilizer(gs,OLD)
assert ts==23
acts=B.stabilizer_actions(gs,ks)
_,weights,*_=cl.pc.active_data()
ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT/'docs'
P05 = DOCS/'11d-offshell-work/P05'
FIXED = DOCS/'scalar-superfield-pure-spinor-raw-n8-m2-fixed-hit-20261201.json'
FIXED_SHA = '894b236952c917e96632110e7b5ced82364f402a769a3cb96fc25dbdcf401dd2'
profiles=[]

def solve(cols,y,keys=None):
 rows=B.matrix([*cols,y])
 if keys is not None:rows={k:rows[k] for k in keys if k in rows}
 n=len(cols)
 r,k=cl.exact_kernel(rows,n+1)
 h=next((v for v in k if v[-1]),None)
 assert h is not None,(r,len(cols))
 return [F(-x,h[-1]) for x in h[:-1]]
def lin(a,xx):
 v=defaultdict(F)
 for c,x in zip(a,xx):
  if c:
   for k,d in x.items():v[k]+=c*d
 return B.clean(v)
def ac(c,u,m,e):
 rad,spin,*_=c
 for v,num in spin[u].items():yield (v,m,e),int(num)
 for q,num in B.exterior(m,rad).items():yield (u,q,e),2*num
 if e is not None:
  for h,num in rad[e].items():yield (u,m,h),2*num
def root_data(g):
 cols=[{i:c for (i,j),c in g.items() if j==l} for l in range(16)]
 return cols,[{i:2*c for i,c in cl.pc.spinlift(cols,u).items()} for u in range(256)]
products=[(g,root_data(g)) for g in gs if not any(
 sum(g.get((i,k),0)*g.get((k,j),0) for k in range(16))
 for i in range(16) for j in range(16))]
assert len(products)==32
def coeff_eq(j,r,spinor,global_dim=None):
 a=j-r
 n=13+r+int(spinor)
 ex=cl.radical_masks(n)
 W={cl.sum_weight(x+y) for x in itertools.combinations_with_replacement((24,31),a)
    for y in itertools.combinations_with_replacement((0,7),r)}
 basis=sorted({(u,m,e) for u in range(256) if u.bit_count()%2==(j+int(spinor)-n)%2
     for e in (list(range(16)) if spinor else [None]) for w in W
     for m in ex.get(tuple(x+y-z for x,y,z in zip(w,weights[u],cl.gram.W[e][1:] if spinor else (0,0,0,0))),())})
 rows=defaultdict(lambda:defaultdict(int))
 for s,c in enumerate(acts):
  const=2*(a*c[2]+r*c[3])
  for i,(u,m,e) in enumerate(basis):
   for key,x in ac(c,u,m,e):rows[s,*key][i]+=x
   if const:rows[s,u,m,e][i]+=const
 rows={k:B.clean(v) for k,v in rows.items() if B.clean(v)}
 free,mod=B.modular_kernel(len(basis),rows)
 val=[{i:B.small_lift(c) for i,c in z.items()} for z in mod]
 assert all(not sum(c*v.get(i,0) for i,c in y.items()) for v in val for y in rows.values())
 enc=[{basis[i]:c for i,c in v.items()} for v in val]
 profile=dict(ghost=j,radical_lambda_degree=r,spinor_spectator=spinor,
              weight_space=len(basis),stabilizer_nullity=len(enc),root_cuts=[])
 profiles.append(profile)
 if global_dim is not None:
  for g,c in products:
   if len(enc)==global_dim:break
   da=any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16))
   dr=any(sum(g.get((i,j),0) for j in (0,7)) for i in range(16))
   deg=a*da+r*dr
   if not deg:continue
   @lru_cache(None)
   def acts0(key):return tuple(ac(c,*key))
   roots=defaultdict(dict)
   for k,x in enumerate(enc):
    for _ in range(deg+1):
     v=defaultdict(F)
     for h,b in x.items():
      for t,m in acts0(h):v[t]+=b*m
     x=B.clean(v)
    for h,b in x.items():roots[h][k]=b
   nr,ker=cl.exact_kernel(roots,len(enc))
   if nr:
    enc=[lin(v,enc) for v in ker]
    profile['root_cuts'].append(len(enc))
  assert len(enc)==global_dim
 return [{(r,*k):v for k,v in x.items()} for x in enc]
def clean_x(x):
 return {(r,u,m):v for (r,u,m,e),v in x.items() if v}
def radical(x):
 out=defaultdict(F)
 h=cl.pc.metric_signs()
 for (r,u,m),v in x.items():
  for i in range(16):
   if i not in m:
    q=(i,)+m
    out[r,u,tuple(sorted(q)),15-i]+=v*h[i]*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(out)
def d(x,point):
 groups=defaultdict(dict)
 for (r,u,m,e),v in x.items():groups[e][r,u,m]=v
 return {(*k,e):v for e,xx in groups.items() for k,v in ct.diff(xx,point).items()}

def spec(j,x):
 y={}
 for (r,u,m,*E),v in x.items():
  ww=tuple(a-b+c for a,b,c in zip(cl.sum_weight(m),weights[u],cl.gram.W[E[0]][1:] if E else (0,0,0,0)))
  power=ct.dot(ct.ETA,ww)+2*(j-r)+4*r
  assert power>=0
  if not power:y[r,u,m,*E]=v
 return y


def main():
    assert sha256(ct.ARCHIVE.read_bytes()).hexdigest()==ct.ARCHIVE_SHA
    assert sha256(FIXED.read_bytes()).hexdigest()==FIXED_SHA
    J=json.loads(ct.ARCHIVE.read_bytes())
    with redirect_stdout(StringIO()):
        chars=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
    C=chars
    assert [C['sing'](C['grav'](2,r),C['tensor'](C['tensor'](C['spin'],
                 C['power'](C['U'],2-r,True)),C['Counter'](C['U']))) for r in range(3)]==[18,15,2]
    # Physical representative evaluated on the dense gravitational orbit.
    XX=[clean_x(x) for r in range(4) for x in coeff_eq(3,r,False)]
    keys=[(r,u,tuple(m)) for r,u,m in J['probes']]
    FROZEN=json.loads(FIXED.read_bytes())['reconstruction']
    y={k:F(v) for k,v in zip(keys,FROZEN['reference_field']) if F(v)}
    assert B.rank({k:{i:x.get(k,0) for i,x in enumerate(XX)} for k in keys},len(XX))==len(XX)
    cx=solve(XX,y,keys)
    X=lin(cx,XX)
    assert {k:X[k] for k in keys if X.get(k)}==y
    assert not ct.diff(X,OLD)
    AV=[{(r,u,tuple(m)):F(z) for r,u,m,z in x} for x in J['gauge_evaluation_basis']]
    assert B.rank(B.matrix([*[ct.diff(v,OLD) for v in AV],X]),17)==13
    assert all([str(ct.diff(x,OLD).get(k,0)) for x in AV] == row[:-1]
               for k,row in zip(keys,J['exact_image_and_field_rows']))
    RX=radical(X); assert not d(RX,OLD)
    WV=[x for r,D in enumerate((18,15,2)) for x in coeff_eq(2,r,True,D)]
    WA=[d(x,OLD) for x in WV]
    cw=solve(WA,RX)
    w=lin(cw,WV)
    assert d(w,OLD)==RX

    # Specialize by torus weights at the Cartan point, exactly.
    Y=spec(3,X)
    assert not ct.diff(Y,ct.POINT)
    BV=[spec(2,v) for v in AV]
    BA=[ct.diff(v,ct.POINT) for v in BV]
    cb=solve(BA,Y)
    b=lin(cb,BV)
    assert ct.diff(b,ct.POINT)==Y
    Z=lin([1,1],[spec(2,w),radical(b)])
    assert not d(Z,ct.POINT)
    assert Z
    assert spec(3,RX)==radical(Y)
    GG=[B.stabilizer_actions(gs,B.stabilizer(gs,p)[1]) for p in (ct.POINT,ct.POINT[1:],ct.POINT[:1])]
    U=[v for r in range(2) for v in S.panel(1,r,weights,GG)[0]]
    D=[S.diff(v) for v in U]
    cz=solve(D,Z)
    assert lin(cz,D)==Z
    assert B.rank(B.matrix([*D,Z]),14)==11
    detector=json.loads((P05/'p05_full32_cartan_radical_detector-20261203.json').read_text())
    detector_value=sum(F(x['coefficient'])*Z.get((r,u,tuple(m),e),0)
                       for x in detector['support'] for r,u,m,e in [x['coordinate']])
    assert detector_value==0
    digits=lambda coeffs:[str(x) for x in coeffs]
    print(json.dumps({
     'schema':'p05-full32-cartan-literal-radical-class-v1',
     'archive_sha256':ct.ARCHIVE_SHA,'fixed_physical_reference_sha256':FIXED_SHA,
     'gravity_point':OLD,'gravity_orbit_tangent_rank':ts,'cartan_point':ct.POINT,
     'global_gravity_ghost_two_compact_spinor_bidegrees':[18,15,2],
     'stabilizer_and_root_profiles':profiles,
     'supports':dict(X=len(X),RX=len(RX),w=len(w),piX=len(Y),b=len(b),z=len(Z)),
     'w_coefficients_in_gravity_value_basis':digits(cw),
     'b_coefficients_in_transported_archived_gauge_basis':digits(cb),
     'z_primitive_coefficients_in_cartan_spinor_ghost_one_basis':digits(cz),
     'verified':dict(dX_zero=True,X_nonboundary=True,gravity_dw_equals_RX=True,
           cartan_db_equals_piX=True,cartan_dz_zero=True,cartan_z_is_d1_boundary=True),
     'rank_d1_adjoined_literal_z':11,'independent_detector_value':str(detector_value)
    },indent=2))


if __name__=="__main__":
    main()
