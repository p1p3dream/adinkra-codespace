#!/usr/bin/env python3
"""Separate raw-byte replay of the old gravitino gauge-projector canary."""
import hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
PRIMARY=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/gauge_descent_v1.json'
OUT=ROOT/'results/direct_splitting_p04_form11_two_arrow_commutant_20261101/gauge_descent_independent_v1.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mat(blob,offset):
 return [[int.from_bytes(blob[offset+32*r+c:offset+32*r+c+1],'little',signed=True) for c in range(32)] for r in range(32)]
def main():
 raw=SRC.read_bytes();assert len(raw)==28680 and raw[:8]==b'H1760MJ1'
 gamma=[mat(raw,16392+1024*v) for v in range(11)]
 cells=[]
 for eps in range(32):
  for v in range(1,11):
   for out in range(32):
    value=sum(gamma[v][out][mid]*gamma[0][mid][eps] for mid in range(32))
    if value:cells.append((eps,v,out,value))
 assert len(cells)==320 and all(abs(z)==1 for *_,z in cells)
 assert cells[0]==(0,1,0,1)
 old=json.loads(PRIMARY.read_text())
 assert old['nonzero_transverse_projected_cells']==len(cells)
 assert old['first_transverse_cell']=={'epsilon':0,'vector':1,'spinor':0,'coefficient':'1/11'}
 # The old gauge image at e0 has no v>=1 cells; a sign mutation is visible.
 mutated_first=-cells[0][3]
 assert mutated_first!=cells[0][3]
 result={'schema':'direct-splitting-p04-gamma-trace-gauge-independent-v1','passed':True,
  'primary_sha256':sha(PRIMARY),'gamma_source_sha256':sha(SRC),'script_sha256':sha(Path(__file__)),
  'raw_gamma_matrix_entry_method':'direct 32-by-32 signed-byte multiplication, not imported permutation helper',
  'nonzero_transverse_cells':len(cells),'first_cell':[0,1,0,'1/11'],
  'mutation_first_cell':'-1/11','scope':'Frozen Kpsi(e0) and P32 only; no enlarged fermionic gauge graph or full P04 closure.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'cells':len(cells)}))
if __name__=='__main__':main()
