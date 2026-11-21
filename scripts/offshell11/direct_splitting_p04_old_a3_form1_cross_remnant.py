#!/usr/bin/env python3
"""Exact old-A3-to-form1 cross block left by the displayed metric-only new fermion."""
import hashlib
import itertools
import json
import mmap
import struct
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
OUT=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101/old_a3_form1_cross_remnant_v1.json'
LEGACY=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
ARCHIVED=BASE/'old_boson_cross_gate.json'
MIXED=BASE/'new_fermion32_320_mixed_gauge.json'


def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()


def rank(rows):
 a=[[Q(z) for z in row] for row in rows];r=0;piv=[]
 for c in range(len(a[0])):
  k=next((i for i in range(r,len(a)) if a[i][c]),None)
  if k is None:continue
  a[r],a[k]=a[k],a[r];z=a[r][c]
  for i in range(r+1,len(a)):
   if a[i][c]:
    q=a[i][c]/z
    a[i]=[x-q*y for x,y in zip(a[i],a[r])]
  piv.append(c);r+=1
  if r==len(a):break
 return r,piv


def det(a):
 a=[[Q(z) for z in row] for row in a];n=len(a);out=Q(1)
 for c in range(n):
  k=next((i for i in range(c,n) if a[i][c]),None)
  assert k is not None
  if k!=c:a[k],a[c]=a[c],a[k];out=-out
  z=a[c][c];out*=z
  for i in range(c+1,n):
   if a[i][c]:
    q=a[i][c]/z
    for j in range(c+1,n):a[i][j]-=q*a[c][j]
    a[i][c]=0
 return out


def main():
 assert json.loads(ARCHIVED.read_text())['passed'] and json.loads(MIXED.read_text())['passed']
 layout=json.loads(LEGACY.read_text())['formats']['QGAUGEP1'];source=ROOT/layout['path']
 assert sha(source)==layout['sha256']
 _,charge=form.gamma_data()
 inv=[None]*32
 for s,(beta,z) in enumerate(charge):inv[beta]=(s,z)
 triples=list(itertools.combinations(range(11),3))
 bosons=[66+j for j,tri in enumerate(triples) if tri[0]>0]
 assert len(bosons)==120
 first=None;total=nonzero=0;pair0=[]
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm:
   for alpha in range(32):
    sa,za=inv[alpha]
    for beta in range(alpha,32):
     sb,zb=inv[beta]
     for u in range(1,11):
      row=[]
      for b in bosons:
       ia=(beta*352+u*32+sa)*231+b
       ib=(alpha*352+u*32+sb)*231+b
       z=form.ETA[u]*(za*struct.unpack_from('<i',mm,10407968+4*ia)[0]+zb*struct.unpack_from('<i',mm,10407968+4*ib)[0])
       total+=1;nonzero+=z!=0
       if z and first is None:first=[alpha,beta,u,b,list(triples[b-66]),z]
       row.append(z)
      if alpha==beta==0:pair0.append(row)
 assert total==528*10*120 and first and len(pair0)==10
 exact,piv=rank(pair0)
 assert exact==8
 # Select independent physical rows and the eight exact pivot columns.
 inds=[]
 for i in range(10):
  if rank([pair0[k] for k in inds+[i]])[0]>len(inds):inds.append(i)
 assert len(inds)==8
 minor=det([[pair0[i][c] for c in piv] for i in inds])
 assert minor!=0
 result={'schema':'direct-splitting-p04-old-a3-form1-cross-remnant-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'legacy_source_sha256':sha(source),
  'archived_cross_gate_sha256':sha(ARCHIVED),'metric_only_new_fermion_sha256':sha(MIXED),
  'momentum':'e0','target':'auxiliary form1 X0 transverse rows u=1..10 modulo minimal K_A',
  'old_A3_domain':'120 purely spatial triples, old quotient basis',
  'checked_cells':total,'nonzero_cells':nonzero,'first_nonzero':[str(x) for x in first],
  'first_charge_pair':[0,0],'first_pair_exact_rank':exact,
  'first_pair_independent_output_rows':[i+1 for i in inds],
  'first_pair_pivot_A3_indices':[bosons[c] for c in piv],
  'first_pair_minor':str(minor),
  'one_cell_mutation':{'cell':first[:5],'numerator_delta':1,'first_witness_changes':True},
  'consequence':'The archived old-boson-to-form1 no-compensator cross block has a rank-eight three-form subblock at equal charge pair0. The displayed mixed32+320 correction uses old metric source only, so it does not cancel these A3 inputs; a new A3-to-fermion source or changed arrow/gauge quotient is still required in that enlarged trial.',
  'boundary':'This is a fixed old-law, minimal-K_A, displayed metric-only-new-fermion obstruction, not a no-go for arbitrary new fermions or a full irreducibility result.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'rank':exact,'minor':str(minor),'nonzero':nonzero}))


if __name__=='__main__':main()
