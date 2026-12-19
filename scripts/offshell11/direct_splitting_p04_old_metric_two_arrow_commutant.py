#!/usr/bin/env python3
"""Two-row old-metric scalar/STF return separators and constant-X commutant."""
import hashlib
import json
import mmap
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as scalar
import p04_aux65_composition_screen as hook

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
BF=BASE/'old_metric_bf_scalar_hook_bridge_v1.json'
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT=BASE/'old_metric_two_arrow_commutant_v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows):
 basis={}
 for row in rows:
  a=[Q(z) for z in row]
  for pivot,b in sorted(basis.items()):
   if a[pivot]:z=a[pivot];a=[x-z*y for x,y in zip(a,b)]
  if any(a):
   pivot=next(i for i,z in enumerate(a) if z);z=a[pivot];basis[pivot]=[x/z for x in a]
 return len(basis)


def main():
 assert json.loads(BF.read_text())['passed']
 layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
 source=ROOT/layout['path']
 assert sha(source)==layout['sha256'] and sys.byteorder=='little'
 scalar.RANK=0;scalar.TRIPLES=[()]
 gamma,_=scalar.gamma_data()
 sol={x['irrep']:x for x in json.loads(SOLUTION.read_text())['per_irrep']}
 cs=[Q(x) for x in sol['form0']['coefficient_matrix'][-1]]
 ch=[Q(x) for x in sol['hook1']['coefficient_matrix'][0]]
 assert len(cs)==6 and len(ch)==24
 srows=[(0,0,0),(0,1,0)]
 hrows=[((0,1),0,1,0),((1,2),0,1,31)]
 scalar_out=[];hook_out=[]
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
   words=memoryview(mem)[10407968:].cast('i')
   try:
    def raw(pair,alpha,u,spin):
     col=hook.PAIRS.index(pair)
     return int(words[(alpha*352+u*32+spin)*231+col])
    for alpha,u,spin in srows:
     old=sum(Q(2*hook.ETA[a]*raw((a,a),alpha,u,spin),66) for a in range(11))
     aux=sum(cs[k]*scalar.y_entry(gamma,order,(),0,u,alpha,spin) for k,order in enumerate(scalar.ORDERS))
     scalar_out.append([old,aux])
    for (a,b),alpha,u,spin in hrows:
     assert a!=b
     old=Q(hook.ETA[a]*hook.ETA[b]*raw((a,b),alpha,u,spin),66)
     aux=sum(ch[k]*(hook.y_entry(gamma,order,(a,b),0,u,alpha,spin)+hook.y_entry(gamma,order,(b,a),0,u,alpha,spin)) for k,order in enumerate(hook.ORDERS))
     hook_out.append([old,aux])
   finally:words.release()
 det_s=scalar_out[0][0]*scalar_out[1][1]-scalar_out[0][1]*scalar_out[1][0]
 det_h=hook_out[0][0]*hook_out[1][1]-hook_out[0][1]*hook_out[1][0]
 assert det_s==Q(135,242) and det_h==Q(-27,484)
 # Unknowns: t, P_00, P_01, P_10, P_11. The two X equations alone
 # leave a two-copy complement; independent Y covectors fix all P entries.
 def equations(covectors):
  rows=[[Q(-1),Q(1),Q(1),Q(0),Q(0)],
        [Q(-1),Q(0),Q(0),Q(1),Q(1)]]
  for y0,y1 in covectors:
   rows.append([y0,-y0,Q(0),-y1,Q(0)])
   rows.append([y1,Q(0),-y0,Q(0),-y1])
  return rows
 ident=[Q(1),Q(1),Q(0),Q(0),Q(1)]
 ranks=[]
 for cov in (scalar_out,hook_out):
  eq=equations(cov)
  assert all(sum(a*b for a,b in zip(row,ident))==0 for row in eq)
  ranks.append([rank(eq[:2]),rank(eq)])
 assert ranks==[[2,4],[2,4]]
 result={'schema':'direct-splitting-p04-old-metric-two-arrow-commutant-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'old_metric_bf_bridge_sha256':sha(BF),
  'aux_solution_sha256':sha(SOLUTION),'legacy_source_sha256':sha(source),
  'gamma_source_sha256':sha(scalar.SOURCE),
  'scalar_input_rows':[list(x) for x in srows],
  'scalar_return_matrix':[[str(z) for z in row] for row in scalar_out],
  'scalar_return_determinant':str(det_s),
  'hook_input_rows':[[list(pair),alpha,u,spin] for pair,alpha,u,spin in hrows],
  'hook_return_matrix':[[str(z) for z in row] for row in hook_out],
  'hook_return_determinant':str(det_h),
  'unknowns':['common_F_scalar','P_oldold','P_oldaux','P_auxold','P_auxaux'],
  'X_to_XY_ranks':ranks,'identity_kernel':[str(z) for z in ident],
  'one_cell_mutation':{'hook_row':0,'old_return_delta':1,'determinant_after_mutation':str(det_h+hook_out[1][1])},
  'old_metric_coordinate_decomposition':'T=(1/2) sum_a eta_a Hraised_aa; U_ab=11 Hraised_ab-2 delta_ab eta_a T; Hraised_ab=eta_a eta_b Hraw_ab. Old X gives exactly one auxiliary scalar and one auxiliary STF-hook copy.',
  'boundary':'Two exact return covectors per old-metric scalar and STF-hook type at p=e0, plus full constant BF bridge. Other missing field types, gauge quotient and closure remain open.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'scalar_det':str(det_s),'hook_det':str(det_h),'ranks':ranks}))


if __name__=='__main__':main()
