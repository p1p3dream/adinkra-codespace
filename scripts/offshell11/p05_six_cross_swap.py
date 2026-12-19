"""Exact opposite-tensor row swap on the two forced cross rows."""
from pathlib import Path
import json,sympy as s
from hashlib import sha256
from collections import defaultdict
from functools import lru_cache
root=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
name='p05_doublet_carrier_spin4_complement_joint_transfer'
rec=(root/(name+'-20261202.json')).read_bytes()
assert sha256(rec).hexdigest()=='2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5'
raw=(root/(name+'_matrix-20261202.json')).read_bytes()
assert sha256(raw).hexdigest()==json.loads(rec)['witness_matrix_sha256']
jt=json.loads(raw)
parse=lru_cache(None)(s.sympify)
swap=list(range(4,8))+list(range(4))+list(range(8,14))
def get(t,ext,ii):
 b=jt['blocks'][t]; n=len(b['adapted_indices']);o=defaultdict(lambda:s.S.Zero)
 for i,j,w in b['base']:
  if i in ext and j in ii:o[ext.index(i),ii.index(j),-1,-1]+=parse(w)
 for idx,h,w in b['transfer']:
  i,j=divmod(idx,n)
  if i not in ext or j not in ii:continue
  h=jt['selected_high_rows'][h]
  assert h>=288
  if h<296:continue
  a,c=divmod(h-296,20);assert 2<=a<18 and 2<=c<18
  tau=lambda z: z+12 if 2<=z<6 else z-12 if 14<=z<18 else z
  if t=='3,1': a,c=tau(a),tau(c)
  o[ext.index(i),ii.index(j),a,c]+=parse(w)
 return {k:v for k,v in o.items() if v}
l=get('1,3',[28,29],list(range(14,28)));r=get('3,1',[26,27],list(range(12,26)))
assert len(l)==len(r)==132
assert {(i,swap[k],a,c):x for (i,k,a,c),x in r.items()}==l
print("Both opposite cross rows agree after the charge-copy and detector swaps, including the constants.")
