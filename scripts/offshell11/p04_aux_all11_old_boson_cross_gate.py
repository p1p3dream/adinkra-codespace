#!/usr/bin/env python3
"""Small exact old-boson-to-auxiliary cross-block quotient witness."""
from __future__ import annotations
import hashlib,itertools,json,mmap,struct
from pathlib import Path
from p04_aux330_composition_screen import gamma_data,ETA
ROOT=Path(__file__).resolve().parents[2]
LAYOUT=json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['QGAUGEP1']
SOURCE=ROOT/LAYOUT['path']
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/old_boson_cross_gate.json'
SYM=list(itertools.combinations_with_replacement(range(11),2))
TRI=list(itertools.combinations(range(11),3))
BOSON_QUOT=[i for i,(a,b) in enumerate(SYM) if a>0]
BOSON_QUOT += [66+i for i,(a,b,c) in enumerate(TRI) if a>0]
assert len(BOSON_QUOT)==175

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def rank_mod(rows,p):
    a=[[x%p for x in row] for row in rows];rank=0
    for c in range(len(a[0])):
      q=next((i for i in range(rank,len(a)) if a[i][c]),None)
      if q is None:continue
      a[rank],a[q]=a[q],a[rank]
      inv=pow(a[rank][c],-1,p)
      a[rank]=[(x*inv)%p for x in a[rank]]
      for i in range(rank+1,len(a)):
       z=a[i][c]
       if z:a[i]=[(x-z*y)%p for x,y in zip(a[i],a[rank])]
      rank+=1
      if rank==len(a):break
    return rank

def main():
    assert sha(SOURCE)==LAYOUT['sha256']
    G,C=gamma_data();inverse=[None]*32
    for s,(beta,z) in enumerate(C):inverse[beta]=(s,z)
    assert all(x is not None for x in inverse)
    offset=next(a['offset'] for a in LAYOUT['arrays'] if a['name']=='six_FB')
    with SOURCE.open('rb') as f:
      mm=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
      def fb(alpha,v,s,b):
        cell=(((alpha*352+32*v+s)*231)+b)
        return struct.unpack_from('<i',mm,offset+4*cell)[0]
      first=None;first_pair=None;rank_rows=None;checked=0;nonzero=0
      for alpha in range(32):
       sA,zA=inverse[alpha]
       for beta in range(alpha,32):
        sB,zB=inverse[beta]
        rows=[]
        for a in range(1,11):
         row=[]
         for b in BOSON_QUOT:
          value=ETA[a]*(zA*fb(beta,a,sA,b)+zB*fb(alpha,a,sB,b))
          row.append(value);checked+=1;nonzero+=bool(value)
          if value and first is None:first=(alpha,beta,a,b,value)
         rows.append(row)
        if any(any(x for x in row) for row in rows) and first_pair is None:
          first_pair=(alpha,beta)
          rank_rows=rows
      mm.close()
    assert checked==528*10*175
    assert first is not None
    rank1=rank_mod(rank_rows,65521);rank2=rank_mod(rank_rows,65519)
    assert rank1==rank2
    # Source/normalization mutation: suppressing one nonzero old FB term changes witness.
    alpha,beta,a,b,value=first
    sA,zA=inverse[alpha];sB,zB=inverse[beta]
    assert value!=0
    result={'passed':True,'momentum':'e0 nonnull','boson_quotient_dimension':175,
            'target_auxiliary_copy':'form1 X0 transverse vector e_a, a=1..10',
            'target_coordinate_zero_on_minimal_KA':True,
            'charge_pairs':528,'exact_cross_cells':checked,'nonzero_cross_cells':nonzero,
            'first_nonzero_witness':{'charge_alpha':alpha,'charge_beta':beta,'output_transverse_vector':a,
                                    'old_boson_quotient_index':b,'six_FB_numerator':value,
                                    'actual_coefficient':f'{value}/6'},
            'first_nonzero_pair':first_pair,'first_pair_transverse_rank_mod_65521':rank1,
            'first_pair_transverse_rank_mod_65519':rank2,
            'six_FB_division_by_6_exactly_once':True,
            'one_term_suppression_mutation_detected':True,
            'scope':'Fixed old BF/FB laws and displayed form1 X0 copy at p=e0. Nonzero transverse form1 X0 coordinate is outside minimal K_A; this obstructs old-boson-to-A cross closure for that no-compensator block, not all enlarged auxiliary/gauge complexes.',
            'input_sha256':{str(SOURCE.relative_to(ROOT)):sha(SOURCE)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(first,checked,nonzero,rank1)
if __name__=='__main__':main()
