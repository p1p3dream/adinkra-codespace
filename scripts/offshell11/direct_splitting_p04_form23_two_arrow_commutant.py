#!/usr/bin/env python3
"""Exact first-jet X/Y commutant ranks for P04 repeated form55/form165."""
import hashlib,json,sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as f
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
XGATE=ROOT/'results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/receipt.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def add(d,k,z):
 z=d.get(k,0)+z
 if z:d[k]=z
 else:d.pop(k,None)
def insert(basis,row):
 row=list(map(Q,row))
 for pivot,old in sorted(basis.items()):
  if row[pivot]:
   z=row[pivot];row=[a-z*b for a,b in zip(row,old)]
 if not any(row):return False
 pivot=next(i for i,z in enumerate(row) if z);z=row[pivot]
 basis[pivot]=[a/z for a in row]
 return True
def run(rank,gamma,charge,blocks,xgate):
 f.RANK=rank;f.TRIPLES=list(combinations(range(11),rank))
 A=[[Q(z) for z in row] for row in next(b for b in blocks if b['irrep']==f'form{rank}')['coefficient_matrix']]
 PA=((Q(rank,11),Q(-rank,11)),(Q(rank-11,11),Q(11-rank,11)))
 assert all(sum(PA[i][k]*PA[k][j] for k in (0,1))==PA[i][j] for i in (0,1) for j in (0,1))
 assert all(z['modular_rank']==2*len(f.TRIPLES) for z in xgate['blocks'][rank-1]['full_constant_X_surjection'])
 def trace(u,s):
  mid,sg=gamma[u][s]
  return [(v,gamma[v][mid][0],Q(f.ETA[v]*sg*gamma[v][mid][1],11)) for v in range(11)]
 def X(src):
  out={}
  for v,s,z in src:
   for cp in (0,1):
    for j,beta,q in f.source_coefficients(charge,gamma,cp,v,s):add(out,(cp,j,beta),z*q)
  return out
 bx={};xpiv=[];xchecks=0
 for u in range(11):
  for s in range(32):
   base=X([(u,s,Q(1))]);tr=X(trace(u,s));rhs={}
   for (cp,j,beta),z in base.items():
    for out in (0,1):add(rhs,(out,j,beta),PA[out][cp]*z)
   assert tr==rhs
   xchecks+=len(set(tr)|set(rhs))
   for j in range(len(f.TRIPLES)):
    for beta in range(32):
     for out in (0,1):
      x0=base.get((0,j,beta),0);x1=base.get((1,j,beta),0)
      tb=tr.get((out,j,beta),0);bb=base.get((out,j,beta),0)
      row=[-tb,tb-bb,0,0,0,0];row[2+2*out]=x0;row[3+2*out]=x1
      if any(row) and insert(bx,row):xpiv.append({'input':[u,s],'output':[out,j,beta],'row':[str(z) for z in row]})
 assert len(bx)==4
 ident=[Q(1),Q(1),Q(1),Q(0),Q(0),Q(1)]
 split=[Q(1),Q(0),PA[0][0],PA[0][1],PA[1][0],PA[1][1]]
 assert all(sum(a*b for a,b in zip(row,ident))==0 and sum(a*b for a,b in zip(row,split))==0 for row in bx.values())
 def Y(cp,j,alpha):
  out={}
  for u in range(11):
   for s in range(32):
    z=sum(A[cp][i]*f.y_entry(gamma,order,f.TRIPLES[j],0,u,alpha,s) for i,order in enumerate(f.ORDERS))
    if z:out[u,s]=z
  return out
 def P32(y):
  out={}
  for (u,s),z in y.items():
   for v,t,zz in trace(u,s):add(out,(v,t),z*zz)
  return out
 # One direct Y row outside the four-dimensional X rowspace suffices:
 # the common identity is a kernel vector, so the total rank is at most five.
 witness=None;by={k:list(v) for k,v in bx.items()}
 for j in range(len(f.TRIPLES)):
  for alpha in range(32):
   ys=[Y(cp,j,alpha) for cp in (0,1)]
   for cp in (0,1):
    left=P32(ys[cp]);right={}
    for inp in (0,1):
     for cell,z in ys[inp].items():add(right,cell,PA[inp][cp]*z)
    for cell in sorted(set(left)|set(right)):
     delta=left.get(cell,0)-right.get(cell,0)
     if delta:
      row=[left.get(cell,0),ys[cp].get(cell,0)-left.get(cell,0),0,0,0,0]
      row[2+cp]-=ys[0].get(cell,0);row[4+cp]-=ys[1].get(cell,0)
      assert sum(a*b for a,b in zip(row,split))==delta
      assert sum(a*b for a,b in zip(row,ident))==0
      assert insert(by,row) and len(by)==5
      witness={'input_form_axes':list(f.TRIPLES[j]),'charge':alpha,'copy':cp,
       'output_vector':cell[0],'output_spinor':cell[1],
       'P32Y':str(left.get(cell,0)),'YPA':str(right.get(cell,0)),
       'difference':str(delta),'six_variable_row':[str(z) for z in row]}
      break
    if witness:break
   if witness:break
  if witness:break
 assert witness
 return {'form_rank':rank,'target_dimension':2*len(f.TRIPLES),'P_A_trace':[[str(z) for z in row] for row in PA],
  'all_X_intertwining_checked_cells':xchecks,'X_exact_rank':len(bx),'XY_exact_rank':len(by),
  'X_independent_rows':xpiv,'Y_first_independent_row':witness,
  'X_kernel_vectors':[[str(z) for z in ident],[str(z) for z in split]],
  'XY_kernel_vector':[str(z) for z in ident]}
def main():
 assert (f.X0V,f.X1V,f.CHARGE_DUAL)==(1,0,0)
 g,c=f.gamma_data();blocks=json.loads(SOLUTION.read_text())['per_irrep'];xgate=json.loads(XGATE.read_text())
 rows=[run(rank,g,c,blocks,xgate) for rank in (2,3)]
 result={'schema':'direct-splitting-p04-form23-two-arrow-first-jet-commutant-v1','passed':True,
  'source_sha256':sha(SOLUTION),'x_gate_sha256':sha(XGATE),'gamma_source_sha256':sha(f.SOURCE),
  'script_sha256':sha(Path(__file__)),'blocks':rows,
  'common_consequence':'Each form55/form165 two-copy X-only commutant has rank4 on six unknowns and admits an old trace32/traceless320 split. One direct Y first-jet row raises rank to5, leaving only common scalar identity. The frozen form11 block independently does the same. Thus no zero-momentum Lorentz-equivariant projector on the old fermion can separate 32 from320 while commuting with these frozen arrows.',
  'source_isotypic_bridge':'Constant Lorentz-equivariant X maps each source W-isotypic summand into only the matching auxiliary W^2; independently certified full target ranks110/330 make those restrictions surjective. Off-block auxiliary derivative mixing therefore cannot cancel their degree-zero X equations.',
  'derivative_mixing_boundary':'Y has momentum degree1 and no degree0 return term in the frozen P04 candidate. Hence its degree1 commutator uses only zero-momentum projector blocks; positive momentum-degree projector corrections enter at degree2 or higher. Changed arrows, extra fermions, gauge quotients and full auxiliary closure remain untested.'}
 OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
  'ranks':[[r['X_exact_rank'],r['XY_exact_rank']] for r in rows],
  'witnesses':[r['Y_first_independent_row']['difference'] for r in rows]}))
if __name__=='__main__':main()
