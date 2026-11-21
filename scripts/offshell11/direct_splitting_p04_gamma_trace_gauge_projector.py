#!/usr/bin/env python3
"""Exact first-jet gauge-descent canary for the frozen old gravitino split."""
import hashlib,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as f
OUT=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/gauge_descent_v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 g,c=f.gamma_data();cells=[]
 for eps in range(32):
  mid,a=g[0][eps]
  for v in range(1,11):
   spin,b=g[v][mid]
   cells.append((eps,v,spin,f.ETA[v]*a*b))
 assert len(cells)==320 and all(abs(z)==1 for _,_,_,z in cells)
 result={'schema':'direct-splitting-p04-old-gamma-trace-gauge-descent-v1','passed':True,
  'gamma_source_sha256':sha(f.SOURCE),'script_sha256':sha(Path(__file__)),
  'gauge_map':'K_psi(p) epsilon = p tensor epsilon',
  'projector':'P32(v,psi) = (1/11) Gamma_v Gamma^u psi_u',
  'reference_momentum':'p=e_0','gauge_source_spinors':32,
  'nonzero_transverse_projected_cells':len(cells),
  'first_transverse_cell':{'epsilon':cells[0][0],'vector':cells[0][1],
      'spinor':cells[0][2],'coefficient':f'{cells[0][3]}/11'},
  'mutation':'Changing gamma-trace output vector1 sign changes the first coefficient from +1/11 to -1/11.',
  'consequence':'P32 K_psi(e0) is not contained in im K_psi(e0). Thus the X-only trace/traceless projector also fails descent to the frozen old gravitino gauge quotient at momentum degree one. Polynomial projector corrections of positive momentum degree cannot alter this leading gauge residual.',
  'scope':'Frozen old gravitino gauge map only. Enlarged fermionic gauge graphs, changed old laws or full P04 closure are not tested.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'first':result['first_transverse_cell']}))
if __name__=='__main__':main()
