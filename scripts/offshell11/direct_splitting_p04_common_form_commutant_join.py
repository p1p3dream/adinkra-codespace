#!/usr/bin/env python3
"""Exact common first-jet commutant join for the three repeated P04 forms."""
import hashlib,json
from fractions import Fraction as Q
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
P1=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_v1.json'
P23=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/receipt.json'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/common_join_v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def insert(basis,row):
 row=list(map(Q,row))
 for pivot,old in sorted(basis.items()):
  if row[pivot]:
   z=row[pivot];row=[a-z*b for a,b in zip(row,old)]
 if not any(row):return False
 pivot=next(i for i,x in enumerate(row) if x);z=row[pivot]
 basis[pivot]=[x/z for x in row]
 return True
def main():
 one=json.loads(P1.read_text());other=json.loads(P23.read_text())
 assert one['passed'] and other['passed']
 basis={};records=[]
 for k in (1,2,3):
  if k==1:
   xrows=[r['row'] for r in one['X_independent_rows']]
   yrows=[r['row'] for r in one['Y_new_independent_rows']]
  else:
   block=other['blocks'][k-2]
   xrows=[r['row'] for r in block['X_independent_rows']]
   yrows=[block['Y_first_independent_row']['six_variable_row']]
  assert len(xrows)==4 and len(yrows)==1
  for kind,rows in (('X',xrows),('Y',yrows)):
   for row in rows:
    full=[Q(0)]*14;full[:2]=[Q(z) for z in row[:2]]
    full[2+4*(k-1):2+4*k]=[Q(z) for z in row[2:]]
    records.append((k,kind,full))
 for k,kind,row in [r for r in records if r[1]=='X']:
  assert insert(basis,row)
 xrank=len(basis);assert xrank==12
 y_new=[]
 for k,kind,row in [r for r in records if r[1]=='Y']:
  if insert(basis,row):y_new.append(k)
 assert len(basis)==13 and len(y_new)==1
 identity=[Q(1),Q(1)]+[z for _ in range(3) for z in (Q(1),Q(0),Q(0),Q(1))]
 assert all(sum(a*b for a,b in zip(row,identity))==0 for _,_,row in records)
 result={'schema':'direct-splitting-p04-three-form-common-first-jet-commutant-v1','passed':True,
  'form11_input_sha256':sha(P1),'form23_input_sha256':sha(P23),'script_sha256':sha(Path(__file__)),
  'unknown_count':14,'unknown_order':['old_trace_a','old_traceless_b']+[f'form{k}_P{i}{j}' for k in (1,2,3) for i,j in ((0,0),(0,1),(1,0),(1,1))],
  'X_exact_rank':xrank,'XY_exact_rank':len(basis),'kernel_dimension':14-len(basis),
  'first_Y_block_raising_rank':y_new,'identity_kernel_vector':[str(z) for z in identity],
  'boundary':'Frozen P04 old-fermion plus three repeated form11/55/165 X-degree0/Y-degree1 arrows only. Exact common zero-momentum Lorentz-equivariant commutant is scalar. Higher-degree derivative mixing cannot restore a constant split at first jet, but full gauge quotient/auxiliary closure/new arrows remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'rank':[xrank,len(basis)]}))
if __name__=='__main__':main()
