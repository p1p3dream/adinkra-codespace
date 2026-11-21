#!/usr/bin/env python3
"""Check whether the six-irrep gauge separator extends to all 11 X0 irreps."""
from __future__ import annotations
import hashlib,json
from fractions import Fraction
from itertools import combinations,permutations
from pathlib import Path
from p04_aux330_composition_screen import gamma_data,word,ETA,IDENTITY
from certify_charge_channel_basis import product
from p04_aux_hook_projector import hook
import p04_aux_form_degree01_screen as form
ROOT=Path(__file__).resolve().parents[2]
SEP=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_separator.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_separator_screen.json'
FILES=[('form0',0,'results/direct_splitting_p04_aux_form0_composition_20261031/receipt.json'),
 ('form4',4,'results/direct_splitting_p04_aux330_composition_20261031/receipt.json'),
 ('form5',5,'results/direct_splitting_p04_aux_form5_composition_20261031/receipt.json'),
 ('hook4',4,'results/direct_splitting_p04_aux_hook4_20261031/composition_receipt.json'),
 ('hook5',5,'results/direct_splitting_p04_aux_hook5_20261031/composition_receipt.json')]
G,C=gamma_data()

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def form_values(r,alpha,beta,eps,u,s):
    form.RANK=r;form.TRIPLES=list(combinations(range(11),r))
    orders=list(permutations('Apu'))
    values=[[0]*6 for _ in range(2)]
    for kind in (0,1):
      for j,got,x in form.source_coefficients(C,G,kind,0,eps):
       if got!=beta:continue
       tri=form.TRIPLES[j]
       for q,order in enumerate(orders):values[kind][q]+=x*form.y_entry(G,order,tri,0,u,alpha,s)
    return [x for row in values for x in row]

def hook_values(k,alpha,beta,eps,u,s):
    orders=[('A','p','i','u'),('A','p','u','i'),('i','p','u','A'),('p','A','u','i')]
    values=[0]*4
    for i in range(11):
      for J in combinations(range(11),k):
       x=hook(k,i,J,0,eps).get(beta,0)
       if not x:continue
       factors={'A':word(G,J),'i':G[i],'p':G[0],'u':G[u]}
       metric=ETA[i]*ETA[u]
       for j in J:metric*=ETA[j]
       for q,order in enumerate(orders):
        action=IDENTITY
        for name in order:action=product(action,factors[name])
        t,z=action[alpha]
        if t==s:values[q]+=x*metric*z
    return values

def main():
    sep=json.loads(SEP.read_text());lam=[int(sep['primitive_left_separator_nonzero_entries'].get(str(i),0)) for i in range(44)]
    rows=sep['first_seven_unsym_rows'];assert len(rows)==7
    reports=[]
    for name,r,rel in FILES:
      p=ROOT/rel;d=json.loads(p.read_text());values=[]
      for q in range(d['candidate_compositions']):
        col=[Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][q]]
        for alpha,beta,eps,u,s in rows:
          raw=form_values(r,alpha,beta,eps,u,s) if name.startswith('form') else hook_values(r,alpha,beta,eps,u,s)
          col.append(Fraction(raw[q]))
        values.append(sum(a*b for a,b in zip(lam,col)))
      reports.append({'irrep':name,'candidate_count':len(values),
                      'separator_nonzero_candidates':sum(bool(x) for x in values),
                      'separator_values':[str(x) for x in values],
                      'receipt_sha256':sha(p)})
    out={'passed':True,'all11_old_separator_remains_valid':all(x['separator_nonzero_candidates']==0 for x in reports),
         'reports':reports,'seven_row_separator_sha256':sha(SEP),
         'scope':'Tests only whether prior exact seven-row separator annihilates five additional irreps. A nonzero value means new linear screen is required, not existence of gauge-compatible correction.'}
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(out['all11_old_separator_remains_valid'],[(x['irrep'],x['separator_nonzero_candidates']) for x in reports])
if __name__=='__main__':main()
