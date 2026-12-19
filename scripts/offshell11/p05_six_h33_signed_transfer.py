"""Exact signed Kraus ranks for the chiral-independent H33 detector maps."""
import json, pathlib
from hashlib import sha256
from functools import lru_cache
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm
import sympy as s
base=pathlib.Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'; nm='p05_doublet_carrier_spin4_complement_joint_transfer'
d=json.load(open(base/(nm+'_matrix-20261202.json')));r=json.load(open(base/(nm+'-20261202.json'))); v=lru_cache(None)(s.sympify)
assert sha256((base/(nm+'-20261202.json')).read_bytes()).hexdigest()=='2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5'
assert sha256((base/(nm+'_matrix-20261202.json')).read_bytes()).hexdigest()==r['witness_matrix_sha256']
for k,sec in r['isotypes'].items():
 sub=next(h['fixed_minor'] for h in sec['nonzero_branch_fixed_minors'] if set(h['allowed_nonzero_types'])=={'24','42'})
 ix,iy=sub['rows'],sub['columns'];l=d['blocks'][k];n=sec['adapted_size']
 maps=[{},{}]
 for a,b,z in l['transfer']:
  i,j=divmod(a,n);h=d['selected_high_rows'][b]
  if i not in ix or j not in iy:continue
  if h <296: assert h>=288;continue
  u,w=divmod(h-296,20);i=ix.index(i);j=iy.index(j)
  for mp,(x,y) in zip(maps,[(u,w),(w,u)]):mp[i*20+x,j*20+y]=v(z)
 sig=[]
 for m in maps:
  rows=sorted({i for i,j in m});cols=sorted({j for i,j in m})
  if ix==iy:
   assert rows==cols
   S=s.SparseMatrix(len(rows),len(cols),{(rows.index(i),cols.index(j)):v for (i,j),v in m.items()});sig.append(inertia(dm(S))['inertia'][:2])
  else:
   S=s.SparseMatrix(len(rows),len(cols),{(rows.index(i),cols.index(j)):v for (i,j),v in m.items()});sig.append(dm(S).rank())
 S=s.SparseMatrix(n,n,{(i,j):v(z) for i,j,z in l['base']}).extract(ix,iy)
 bs=inertia(dm(S))['inertia'] if ix==iy else dm(S).rank()
 if k=='1,1':assert bs==[6,10,0] and sig[0]==[9,0]
 if k in ('1,3','3,1'):assert bs==[9,5,0] and sig[0]==[0,3]
 print(k,bs,sig,flush=True)
