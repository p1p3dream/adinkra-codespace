#!/usr/bin/env python3
"""Conditional forward-exterior cross reads for the selected row-72 pivot."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_fold_row72_first import A,B,J,N,P,Q,ERRORS,inputs,Dual,old


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('row72',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.row72)
    assert s['unit']==55194 and s['residual_unknown']
    g=s['gains'][0]
    k=tuple(g['id'])
    assert k==('two_form','31111',0,0,'full') and g['row']==72 and g['read']==23727
    assert len(s['cross_reads'])==1 and s['cross_reads'][0]['row']==73 and 'blocker' in s['cross_reads'][0]
    assert len(s['gains'])==1
    W72=np.asarray(s['bare_functionals']['72'],dtype=np.int64)
    ws,_=inputs()
    st=monotonic()
    out=dict(schema='p05-d9-fold-cross-forward-v1',parent=N.W.digest(a.row72),
             unit=55194,new_pivot=k,retained_rows=s['common_rows'],selected_row=72,
             cross_reads=[],earlier_single_transpose_stop=s['cross_reads'][0],
             no_candidate_or_source_replay=True,no_cap_increase=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        o=a.out.with_suffix('.tmp')
        o.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        o.replace(a.out)
    save()
    for row in (73,75):
        w=np.asarray(s['bare_functionals'][str(row)],dtype=np.int64)
        use=np.flatnonzero(w)
        d=Dual([ws[42+j] for j in use],w[None,use],lambda _:None,check_left=False)
        rec=dict(id=k,row=row,route='folded right to forward exterior descendants',functional=w.tolist(),
                 support=len(use))
        try:
            f,l,r,n=d.reader.high(*k[:2])
            pp,num=d.packet_data(k[0],k[-1],f)
            h=tuple(map(int,k[1]))
            plan=Q.FactoredPlan(f,h,{r[2] for r in pp})
            rhs,z=B.S.full_right(f,plan,r[k[3]],pp,Q.CAP)
            nu=n['copy_normalization']['unit_norms'][k[3]]
            assert z['norm_inverse']==pow(nu,-1,P)==s['attempts'][0]['proof']['right_norm_inverse']
            rec.update(right=z,normalization=n,folded_packets=len(pp),raw_packets=num)
            out['cross_reads'].append(rec)
            save()
            val,l0=B.C.compact_columns(f,plan,l[k[2]],pp,[rhs],1,Q.CAP-z['moves'])
            v=val[0][0]
            w1=(w-v*pow(g['read'],-1,P)*W72)%P
            y=(s['initial_residual'][str(row)]-v*g['modular_correction'])%P
            assert z['moves']+l0['moves']<=Q.CAP
            rec.update(raw=v,corrected=v,left=l0,new_functional=w1.tolist(),new_residual=y,
                       total_moves=z['moves']+l0['moves'])
        except ERRORS as exc:
            rec['blocker']=repr(exc)
            if rec not in out['cross_reads']:
                out['cross_reads'].append(rec)
        save()
        print(row,rec.get('corrected'),rec.get('blocker'),rec.get('new_residual'),flush=True)
    out['all_needed_crosses_certified']=all('corrected' in x for x in out['cross_reads'])
    save()


if __name__=='__main__':
    main()
