#!/usr/bin/env python3
"""First-normal test on the literal Cartan null-rotation gauge parameter."""
import json,runpy
from hashlib import sha256
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import p05_full32_cartan_null_rotation_obstruction as N
L=N.L; B=N.B; cl=N.cl; ct=N.ct; OLD=ct.OLD_POINT; PT=ct.POINT
P05=L.P05
def read(name,sha):
    data=(P05/f'p05_full32_cartan_{name}-20261203.json').read_bytes()
    assert sha256(data).hexdigest()==sha
    return json.loads(data)
RAD_SHA='6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca'
ROT_SHA='84d2736dbfd4e3f4fd9474a0f5aae8f798376a73beb05c094d30c14c89246bf5'

def main():
    jr=read('literal_radical_class',RAD_SHA)
    nr=read('null_rotation_obstruction',ROT_SHA)
    data=ct.ARCHIVE.read_bytes()
    assert sha256(data).hexdigest()==ct.ARCHIVE_SHA
    g=json.loads(data)
    AV=[{(r,u,tuple(m)):F(z) for r,u,m,z in x} for x in g['gauge_evaluation_basis']]
    b=L.lin(map(F,jr['b_coefficients_in_transported_archived_gauge_basis']),[L.spec(2,v) for v in AV])
    wv=[v for r,q in enumerate(nr['global_gravity_ghost_two_vector_bidegrees']) for v in N.panel(2,r,OLD,N.ext_acts(L.ks),q,True)]
    w=L.lin(map(F,nr['gravity_w_coefficients']),wv)
    Z=L.lin([1,-1],[N.spec(2,w),N.rotate(2,b,PT)])
    assert len(Z)==nr['support_z'] and not L.d(Z,PT)
    m=nr['literal_obstruction_minor']
    for (r,u,word,e),row in zip(m['rows'],m['matrix']):
     assert Z.get((r,u,tuple(word),e),0)==F(row[-1])
    ell={(i,j):F(values[6,],2) for (i,j,r),values in N.tbl.items() if r==1 and (6,) in values}
    assert ell=={(i,15-i):h for i,h in cl.pc.metric_signs().items()}
    def normal(x,point):
     out=defaultdict(F)
     for (r,u,m,e),v in x.items():
      for i,c in point:
       if i<16 and 15-i in m:
        j=15-i
        idx=m.index(j)
        out[r+1,u,m[:idx]+m[idx+1:],e]-=v*c*ell[i,j]*(-1)**(idx+u.bit_count())
     return B.clean(out)
    nz=normal(Z,PT)
    assert nz and not L.d(nz,PT)
    with redirect_stdout(StringIO()):
     C=runpy.run_path(str(Path(__file__).with_name('p05_full32_cartan_compact_panel.py')))
    def multB(j,r):
     rem=C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],4-r,True)),C['Counter'](C['V']))
     q=min(r,j-r)
     return sum((-1)**i*C['mult'](C['tensor'](rem,C['symV'](q-i)),tuple(j+2*(k<i) for k in range(4))) for i in range(q+1))
    dims=[[multB(j,r) for r in range(j+1)] for j in range(5)]
    assert dims==[[2],[12,9],[20,25,8],[13,22,10,1],[3,6,3,0,0]]
    def coeff(q,j,r):
     t=PT if r and j-r else (PT[:1] if r else PT[1:])
     return N.panel(j,r,PT,N.ext_acts(B.stabilizer(N.gs,t)[1]),q,False,count=4)
    U=[v for r in range(3) for v in coeff(multB(2,r),2,r)]
    d=[L.d(v,PT) for v in U]
    r=B.rank(B.matrix(d),len(d))
    R=B.rank(B.matrix([*d,nz]),len(d)+1)

    assert (r,R)==(34,34)
    assert all(not L.d(v,PT) for v in d)
    c=[-x for x in L.solve(d,nz)]
    u=L.lin(c,U)
    assert L.d(u,PT)==L.lin([-1],[nz])
    assert not L.lin([1,1],[L.d(u,PT),nz])
    receipt={
     'schema':'p05-full32-cartan-rotation-gauge-first-normal-v1',
     'rotation_sha256':ROT_SHA,'radical_sha256':RAD_SHA,
     'cartan_point':PT,'normal_clifford_word':[6],'normal_gamma_scale':'1/2',
     'normal_radical_bilinear':[(i,j,str(c)) for (i,j),c in sorted(ell.items())],
     'ghost_and_radical_count':[[2,2],[3,4]],
     'compact_vector_bidegrees_0_through_4':dims,
     'verified_literal_incoming_minor_rows':len(m['rows']),
     'z_rot_support':len(Z),'normal_output_support':len(nz),
     'd2_rank':r,'d2_rank_adjoining_actual_normal':R,
     'first_order_u_coefficients':[str(x) for x in c],
     'first_order_u_evaluation_support':len(u),
     'checked_full_equation':True,
     'literal_z_rot_evaluation':[(r,u,m,e,str(v)) for (r,u,m,e),v in sorted(Z.items())],
     'scope':'This literal gauge cycle has a regular lift modulo delta squared. No all-orders lifting statement.',
    }
    print(json.dumps(receipt,indent=2))


if __name__=="__main__":
    main()
