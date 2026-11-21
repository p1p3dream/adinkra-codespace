#!/usr/bin/env python3
"""Six-variable exact commutant rank for P04 old-fermion/form11 X,Y arrows."""
import hashlib,json,sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as f
SOURCE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
TWO=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/receipt.json'
OUT=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def add(d,k,v):
 z=d.get(k,0)+v
 if z:d[k]=z
 else:d.pop(k,None)
def insert(basis,row):
 row=list(map(Q,row))
 for pivot,old in sorted(basis.items()):
  if row[pivot]:
   factor=row[pivot]
   row=[x-factor*y for x,y in zip(row,old)]
 if not any(row):return False
 pivot=next(i for i,x in enumerate(row) if x)
 row=[x/row[pivot] for x in row]
 basis[pivot]=row
 return True
def main():
 assert (f.X0V,f.X1V,f.CHARGE_DUAL)==(1,0,0)
 f.RANK=1;f.TRIPLES=list(combinations(range(11),1));g,c=f.gamma_data()
 A=[[Q(z) for z in row] for row in next(b for b in json.loads(SOURCE.read_text())['per_irrep'] if b['irrep']=='form1')['coefficient_matrix']]
 def trace(u,s):
  mid,sg=g[u][s]
  return [(v,g[v][mid][0],Q(f.ETA[v]*sg*g[v][mid][1],11)) for v in range(11)]
 def X(src):
  d={}
  for v,s,z in src:
   for cp in (0,1):
    for j,b,q in f.source_coefficients(c,g,cp,v,s):add(d,(cp,j,b),z*q)
  return d
 bx={};by={};xrows=yrows=0;xpiv=[];ypiv=[]
 for u in range(11):
  for s in range(32):
   base=X([(u,s,Q(1))]);tr=X(trace(u,s))
   for j in range(11):
    for beta in range(32):
     for out in (0,1):
      x0=base.get((0,j,beta),0);x1=base.get((1,j,beta),0)
      tb=tr.get((out,j,beta),0);bb=base.get((out,j,beta),0)
      row=[-tb,tb-bb,0,0,0,0]
      row[2+2*out]=x0;row[3+2*out]=x1
      if any(row):
       xrows+=1
       if insert(bx,row):xpiv.append({'input':[u,s], 'output':[out,j,beta], 'row':[str(z) for z in row]})
 assert len(bx)==4
 by={k:list(v) for k,v in bx.items()}
 def Y(cp,j,alpha):
  d={}
  for u in range(11):
   for s in range(32):
    z=sum(A[cp][i]*f.y_entry(g,order,f.TRIPLES[j],0,u,alpha,s) for i,order in enumerate(f.ORDERS))
    if z:d[u,s]=z
  return d
 def P(y):
  d={}
  for (u,s),z in y.items():
   for v,t,zz in trace(u,s):add(d,(v,t),z*zz)
  return d
 for j in range(11):
  for alpha in range(32):
   ys=[Y(cp,j,alpha) for cp in (0,1)];ps=[P(y) for y in ys]
   for cp in (0,1):
    for cell in set(ys[0])|set(ys[1])|set(ps[cp]):
     y=ys[cp].get(cell,0);z=ps[cp].get(cell,0)
     row=[z,y-z,0,0,0,0]
     row[2+cp]-=ys[0].get(cell,0);row[4+cp]-=ys[1].get(cell,0)
     if any(row):
      yrows+=1
      if insert(by,row):ypiv.append({'input':[cp,j,alpha],'output':list(cell),'row':[str(v) for v in row]})
 assert len(by)==5
 identity=[Q(1),Q(1),Q(1),Q(0),Q(0),Q(1)]
 oldtrace=[Q(1),Q(0),Q(1,11),Q(-1,11),Q(-10,11),Q(10,11)]
 assert all(sum(a*b for a,b in zip(row,identity))==0 for row in list(bx.values())+list(by.values()))
 assert all(sum(a*b for a,b in zip(row,oldtrace))==0 for row in bx.values())
 assert any(sum(a*b for a,b in zip(row,oldtrace))!=0 for row in by.values())
 result={'schema':'direct-splitting-p04-form11-two-arrow-six-variable-commutant-v1','passed':True,
  'source_sha256':sha(SOURCE),'two_arrow_sha256':sha(TWO),'script_sha256':sha(Path(__file__)),
  'unknown_order':['old_trace_a','old_traceless_b','aux_P00','aux_P01','aux_P10','aux_P11'],
  'X_nonzero_equations':xrows,'Y_nonzero_equations':yrows,'X_exact_rank':len(bx),'XY_exact_rank':len(by),
  'X_independent_rows':xpiv,'Y_new_independent_rows':ypiv,
  'X_kernel_vectors':[[str(z) for z in identity],[str(z) for z in oldtrace]],
  'XY_kernel_vector':[str(z) for z in identity],
  'boundary':'Exact degree0/1 commutant of frozen P04 old-fermion trace32/traceless320 and two-copy form11 X,Y subdiagram at p=e0. Polynomial higher-derivative projector jets cannot repair Y first-jet rank. Full auxiliary/gauge closure and irreducibility open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'ranks':[len(bx),len(by)],'rows':[xrows,yrows],'new_Y_row':ypiv[0]}))
if __name__=='__main__':main()
