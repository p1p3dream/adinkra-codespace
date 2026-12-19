import sys,json,hashlib
from fractions import Fraction
from itertools import combinations
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eq40_nonzero_h_canary import ROOT,LAYOUT,SOURCE,permutation,product,coefficient,metric
from conditional_eq25_free_span import gamma_pair_lower
from p2_compensated_scalar_gate import add,scale,ZERO
with SOURCE.open('rb') as stream:
 stream.seek(8+2*1024*8); gamma=[permutation(stream.read(1024)) for _ in range(11)]; C=permutation(stream.read(1024))
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT['sha256']
basis=json.loads((ROOT/'results/fk_eq40_20261031/eq25-free-frame-basis.json').read_text())
assert basis['schema'] == 'fk-eq25-free-scalar-twoform-frame-basis-v1'
scalar=next(c for c in basis['columns'] if c['kind']=='d_scale' and c['local_coordinate']==0)
frame={e['index']:(Fraction(*e['real']),Fraction(*e['imaginary'])) for e in scalar['response']}
for a,b,c in combinations(range(11),3):
 G=product(product(product(gamma[a],gamma[b]),gamma[c]),C)
 for col,(row,sign) in enumerate(G):
  assert coefficient(G,col,row)==-sign
def curl_potential(P,axis):
 out={}
 for q in combinations(range(11),4):
  val=ZERO
  for slot,x in enumerate(q):
   if x==axis: val=add(val,scale(P.get(q[:slot]+q[slot+1:],ZERO),(-1)**slot))
  if val!=ZERO:out[q]=val
 return out
def frame_curl(axis,eps):
 P={}
 for a,b,c in combinations(range(11),3):
  val=ZERO
  for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
   mat=product(C,gamma_pair_lower(gamma,x,y))
   for spin in range(32):
    v=frame.get(z*32+spin,ZERO); sign=coefficient(mat,eps,spin)
    if sign:val=add(val,scale(v,sign))
  if val!=ZERO:P[(a,b,c)]=val
 return curl_potential(P,axis)
def scalar_curl(axis,eps,source_a=0):
 A=product(C,gamma[axis])
 # check sym
 for i in range(32):
  for j in range(32): assert coefficient(A,i,j)==coefficient(A,j,i)
 P={}
 for a,b,c in combinations(range(11),3):
  G=product(product(product(gamma[a],gamma[b]),gamma[c]),C)
  val=0
  for g in range(32):
   for d in range(g+1,32):
    cg=coefficient(G,g,d)
    if not cg:continue
    val+=cg*(-coefficient(A,d,eps)*(g==source_a)+coefficient(A,g,eps)*(d==source_a))
  if val:P[(a,b,c)]=(Fraction(0),Fraction(val,2))
 return curl_potential(P,axis)
zero_axis = [scalar_curl(0, eps) for eps in range(32)]
right_axis = [frame_curl(0, eps) for eps in range(32)]
assert sum(bool(x) for x in right_axis) == 30
assert right_axis[16][(0,1,2,3)] == (Fraction(0), Fraction(-3,32))
assert zero_axis[16].get((0,1,2,3),ZERO) == ZERO
assert zero_axis[16][(0,2,3,10)] == (Fraction(0), Fraction(-1,2))
positive = scalar_curl(2,0)
assert positive
out = {
  "schema": "fk-scalar-second-jet-candidate-screen-v1",
  "source_scalar_first_jet": "Psi=theta_0, with D_0 Psi at theta=0 equal to 1",
  "momentum_for_obstruction": "e0",
  "candidate": "sum_{gamma<delta} (Gamma_[abc] C)_{gamma delta} D_[gamma D_delta] Psi",
  "derivative_convention": "D=partial_theta+(i/2)(C Gamma(p))theta; Q=partial_theta-(i/2)(C Gamma(p))theta",
  "candidate_dQ_curl_nonzero_epsilon_rows": sum(bool(x) for x in zero_axis),
  "candidate_dQ_curl_cells_checked": 32*330,
  "eq25_scalar_frame_nonzero_epsilon_rows": sum(bool(x) for x in right_axis),
  "eq25_scalar_frame_first_witness": {"epsilon":16,"fourform":[0,1,2,3],"imaginary":"-3/32"},
  "candidate_same_cell": {"epsilon":16,"fourform":[0,1,2,3],"imaginary":"0"},
  "candidate_nonzero_control": {"epsilon":16,"fourform":[0,2,3,10],"imaginary":"-1/2"},
  "candidate_p_e2_positive_control": {"epsilon":0,"nonzero_fourform_cells":len(positive)},
  "clifford_payload_sha256": LAYOUT["sha256"],
  "eq25_basis_sha256": hashlib.sha256((ROOT/'results/fk_eq40_20261031/eq25-free-frame-basis.json').read_bytes()).hexdigest(),
  "boundary": "Excludes adding a scalar-only, momentum-degree-zero, antisymmetric two-D three-form to A3=cP40 against the p2-compensated Eq25 frame for the full independent scalar source. Does not identify physical A3 or gravitino; higher derivatives, momentum-dependent maps and different extraction are outside the test."
}
path=ROOT/'results/fk_eq40_20261031/scalar-second-jet-candidate-screen.json'
path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print(path)
print(json.dumps(out,indent=2,sort_keys=True))
