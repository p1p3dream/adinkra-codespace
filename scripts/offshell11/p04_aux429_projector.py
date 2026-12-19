#!/usr/bin/env python3
"""Exact integer Young and trace projection for the 429 hook source."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
from p04_aux65_composition_screen import gamma_data, form_spinor_pair, ETA
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux429_composition_20261031/projector_receipt.json'
G,C=gamma_data()

def B(a,b,s):
    if a==b:return None,0
    if a<b:return form_spinor_pair(C,G,(a,b),s)
    t,z=form_spinor_pair(C,G,(b,a),s);return t,-z

def T(i,j,k,v,s):
    if i!=v:return None,0
    t,z=B(j,k,s);return t,ETA[v]*z

def H(i,j,k,v,s):
    # Integral 30 times traceless hook projection on V tensor Lambda2 V.
    out={}
    for coeff,(a,b,c) in [(20,(i,j,k)),(-10,(j,k,i)),(-10,(k,i,j))]:
        t,z=T(a,b,c,v,s)
        if z:out[t]=out.get(t,0)+coeff*z
    if i==j:
        t,z=B(v,k,s)
        if z:out[t]=out.get(t,0)-3*ETA[i]*z
    if i==k:
        t,z=B(v,j,s)
        if z:out[t]=out.get(t,0)+3*ETA[i]*z
    return {t:z for t,z in out.items() if z}

def add(out,source,scale=1):
    for k,v in source.items():out[k]=out.get(k,0)+scale*v
    return {k:v for k,v in out.items() if v}

def main():
    checks={'antisym':0,'cyclic':0,'trace':0};nonzero=None
    for v,s in [(0,0),(1,7),(6,21),(10,31)]:
      for i in range(11):
        for j in range(11):
          for k in range(j+1,11):
            h=H(i,j,k,v,s)
            assert h==add({},H(i,k,j,v,s),-1);checks['antisym']+=1
            cyc=add(add(dict(h),H(j,k,i,v,s)),H(k,i,j,v,s))
            assert not cyc;checks['cyclic']+=1
            if h and nonzero is None:nonzero=(v,s,i,j,k,h)
      for k in range(11):
        tr={}
        for i in range(11):tr=add(tr,H(i,i,k,v,s),ETA[i])
        assert not tr;checks['trace']+=1
    assert nonzero
    receipt={'passed':True,'checks':checks,'nonzero_witness':str(nonzero),
             'formula':'H30=20T(i;jk)-10T(j;ki)-10T(k;ij)-3(eta_ij t_k-eta_ik t_j), T=eta_v delta_iv C Gamma_jk, t_k=C Gamma_vk',
             'scope':'Algebraic projector only, not Lorentz covariance or P04 defect composition',
             'source_sha256':hashlib.sha256((ROOT/'scripts/offshell11/p04_aux429_projector.py').read_bytes()).hexdigest()}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(receipt['passed'],checks,nonzero[:5])
if __name__=='__main__':main()
