#!/usr/bin/env python3
"""The first and second normals of the literal scalar Lorentz descendant."""
import json
from hashlib import sha256
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import p05_full32_cartan_null_lorentz_parameter_screen as Q
S,N,L,B,cl,ct,PT=Q.S,Q.N,Q.L,Q.B,Q.cl,Q.ct,Q.PT
h=cl.pc.metric_signs()
def n5(x):
 out=defaultdict(F)
 for (r,u,m),v in x.items():
  for i,c in PT:
   if i<16 and 15-i in m:
    k=15-i;j=m.index(k)
    out[r+1,u,m[:j]+m[j+1:]]-=v*c*h[i]*(-1)**(j+u.bit_count())
 return B.clean(out)
def d(x):return ct.diff(x,PT)
def sigma():
 Y=Q.rotations()
 G,I=Q.metric()
 out=defaultdict(F)
 for (r,u,m,e),v in Y.items():out[r,u,m]+=v*G.get(e,0)
 return B.clean(out)

LOR_SHA='892efeb7532a9f246b6138cef2b648c0ddfc766d3f825cf4c9e8ae9a349e1293'
FIVE_SHA='2812990eff82073453d49bb10b711c3be2a36288b9715e813bfd1e7897a26051'
THREE_SHA='bd9b4cf79ff3f7a7b55bb0895e5282688836f12af9626bcd4705d5a9d5492a27'


def read(name,h):
 s=(L.P05/f'p05_full32_cartan_{name}-20261203.json').read_bytes()
 assert sha256(s).hexdigest()==h
 return json.loads(s)


def digest(x):
 return sha256(json.dumps([(k,str(v)) for k,v in sorted(x.items())]).encode()).hexdigest()


def main():
 previous=read('null_lorentz_parameter_screen',LOR_SHA)
 five=read('count5_cohomology',FIVE_SHA)
 three=read('ghost_one_minor',THREE_SHA)
 assert three['determinant']=='-6144'
 v=sigma()
 assert v and not d(v)
 # This verifies the literal trace, including its scale, against the old scalar projector.
 G,I=Q.metric()
 minor=previous['results'][0]['exact_augmented_minor']
 assert all(I.get(e,0)*v.get((r,u,tuple(m)),0)/9==F(a[-1])
    for (r,u,m,e),a in zip(minor['rows'],minor['matrix']))
 nz=n5(v)
 assert nz and not d(nz)
 raw=ct.ARCHIVE.read_bytes()
 assert sha256(raw).hexdigest()==ct.ARCHIVE_SHA
 j=json.loads(raw)
 U=[L.spec(2,{(r,u,tuple(m)):F(x) for r,u,m,x in row}) for row in j['gauge_evaluation_basis']]
 X=[d(x) for x in U]
 assert B.rank(B.matrix(X),16)==B.rank(B.matrix([*X,nz]),17)==6
 co=[-x for x in L.solve(X,nz)]
 u=L.lin(co,U)
 assert d(u)==L.lin([-1],[nz])
 b=n5(u);assert b and not d(b)
 gs=B.compact_lie()
 g=[B.stabilizer_actions(gs,B.stabilizer(gs,p)[1]) for p in (PT,PT[1:],PT[:1])]
 _,w,*_=cl.pc.active_data()
 panels={}
 for j in (2,3):
  panels[j]=[z for r in range(j+1) for z in B.panel(j,r,w,g)[0]]
 Y=[d(x) for x in panels[2]]
 m=B.matrix([*Y,b]);rr=B.rank(m,len(Y)+1)
 assert rr==16 and B.rank(B.matrix(Y),22)==15
 W=L.lin(map(F,five['nonboundary_cycle_in_degree_three_evaluation_basis']),panels[3])
 assert W and not d(W)
 rel=L.solve([*Y,W],b)
 assert rel[-1] and L.lin(rel,[*Y,W])==b
 print(json.dumps({
  'schema':'p05-full32-cartan-lorentz-scalar-parameter-order-two-v1',
  'Lorentz_scalar_receipt_sha256':LOR_SHA,'count5_scalar_receipt_sha256':FIVE_SHA,
  'count3_ghost_one_receipt_sha256':THREE_SHA,
  'Cartan_orbit_point':PT,'scalar_contraction':'sum G_ab (Nprime_a z_b)',
  'supports':dict(sigma=len(v),D_sigma=len(nz),u=len(u),D_u=len(b)),
  'evaluated_sigma':[(k,str(c)) for k,c in sorted(v.items())],
  'first_order_coefficients':list(map(str,co)),
  'first_order_correction_evaluation_sha256':digest(u),
  'first_order_image_rank':6,'first_order_augmented_rank':6,
  'second_order_image_rank':15,'second_order_augmented_rank':16,
  'second_order_augmented_minor':B.rank_minor(m,23,16),
  'coefficient_in_sealed_count_five_nonboundary_line':str(rel[-1]),
  'comparison_degree_two_primitive_coefficients':list(map(str,rel[:-1])),
  'scope':'No regular continuation even modulo delta cubed for this literal scalar class on the pinned trait.'
 },indent=2))


if __name__=='__main__':
 main()
