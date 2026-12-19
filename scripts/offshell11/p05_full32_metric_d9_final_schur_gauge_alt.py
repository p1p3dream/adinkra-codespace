#!/usr/bin/env python3
"""Costed, untried final-Schur top-kernel alternative, not a capped-run restart."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json

import p05_full32_metric_d9_nongauge_schur as N
import p05_full32_metric_b8_curvature_pilot as O
from p05_full32_metric_b8_traceless_shapovalov import read_highs,weyl

Q,S,A,W=N.Q,N.S,N.A,N.W
P=N.P


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('orbit',type=Path)
    p.add_argument('gauge',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    st=monotonic()
    words,row,old=N.row_system(a.orbit,a.gauge)
    out=dict(schema='p05-genuine-final-Schur-fresh-gauge-alternatives-v1',
             prior_unit=50786,words=words,final_coefficients=row.tolist(),reads=[],
             old_source_and_top_replayed=False)
    for kernel,h in (('q0h_active_scalar',(2,2,0,0,0)),('q0h_full_weyl',(4,0,0,0,0))):
        try:
            if kernel.endswith('scalar'):
                f=Q.B.Frame()
                stats=next(r['stats'] for r in Q.DATA['modular_top']['scalar_top_blocks']
                           if tuple(r['highest_weight'])==h)
                E,eh=Q.high(f,h,'E',stats['highest_exterior'])
                R,rh=Q.high(f,h,'R',stats['highest_polynomial_spectator'])
                raw=Q.packets(f,True,words=words)
                operator=Q.scalar_right
            else:
                f=O.WeylFrame()
                S.weyl=weyl
                b=A.load(Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json')['highest']
                E,R=read_highs(Path('/tmp/p05_curvature_pilot_20261203/40000'),h,f,b)
                eh,rh=[b[k]['output_sha256'] for k in ('E','R')]
                raw=Q.packets(f,True,words=words)+Q.packets(f,False,words=words)
                operator=S.full_right
            pp=N.Z.fold(raw,row,0)
            plan=Q.FactoredPlan(f,h,{q[2] for q in pp})
            rec=dict(type=kernel,h=h,left_sha256=eh,right_sha256=rh,packets=len(pp),
                     live_packets=sum(q[2] in plan.targets for q in pp),
                     nodes=len(plan.path),abstract_moves=plan.work)
            out['reads'].append(rec)
            rhs,d=operator(f,plan,R[0],pp,Q.CAP)
            rec['right']=d
            v,l=N.X.left_transpose(f,plan,[E[0]],pp,rhs,Q.CAP-d['moves'])
            rec.update(value=v[0],left=l,total_moves=d['moves']+l['moves'])
            print(kernel,rec,flush=True)
            if v[0]:
                out.update(joint_unit=50786*v[0]%P,rank_lower=52)
                break
        except RuntimeError as e:
            rec['blocker']=repr(e)
            print(kernel,rec['blocker'],flush=True)
    out['seconds']=monotonic()-st
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
