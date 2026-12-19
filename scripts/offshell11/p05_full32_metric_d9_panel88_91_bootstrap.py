#!/usr/bin/env python3
"""Open one four-row panel after a verified literal carry."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    A,B,N,P,Q,J,Dual,WeylFrame,weyl,restore,measure,inputs,ERRORS,projection_form)
from p05_full32_metric_d9_panel83_grouped_cache import sha,d9
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN,native
from p05_full32_metric_d9_panel88_weyl_materialize import rebind
from p05_full32_metric_d9_disjoint_panels import Panel
from p05_full32_metric_b8_two_form_pilot import bivector_weyl


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--start',type=int,choices=(88,92,96,100),default=88)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    p=A.load(x.carry)
    start=x.start
    if start==88:
        assert p['literal_full_substitution']
        u=p['natural_unit88']
    elif start==92:
        assert sha(x.carry)=='3d7bfe5874958aed5c4fb5e9ff408fa18fefec8424fb0543b4c6463e4dbc3c8f'
        p=p['literal_natural92_carry']
        u=p['unit']
        assert u==30757
    else:
        full=p[f'verified_all_{start}_common_product']
        p=p[f'literal_natural{start}_carry']
        u=p['unit']
        assert full==p['verified_product'] and u
    words,y=inputs()
    assert p['verified_product']==y[:start].tolist()
    tops=list(map(tuple,p['top_ids']))
    piv=list(map(tuple,p['kernel_ids']))
    H=np.array(p['corrected_kernel'],dtype=np.int64)
    T=np.array(p['tau'],dtype=np.int64)
    assert J.determinant(H,P)*8949%P==u
    raw={tuple(k):{j:v for j,v in enumerate(a,42) if v is not None} for k,a in p['raw_cache']}
    rows=list(range(start,start+4))
    wl=[words[i] for i in rows]
    out=dict(schema=f'p05-d9-panel{start}-{start+3}-sequential-bootstrap-v1',carry=sha(x.carry),old_unit=u,
        rows=rows,prime=P,cap=Q.CAP,literal_reads=[],dual_groups=[])
    out[f'verified_{start}_common_substitution']=True
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   new_cache=[(k,[v.get(i) for i in rows]) for k,v in raw.items() if any(j in v for j in rows)])
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    def cp(a):
        out['literal_reads'].append(a);save()
    save()
    stage='archived Weyl and two-form normalization'
    try:
        f=WeylFrame()
        pr=A.load(d9('panel86_87_weyl_next'))
        bs=A.load(FROZEN.with_suffix('.json'))
        new_bases=[d9('panel92_95_weyl_roster')] if start>=96 else []
        if start>=100:new_bases += [d9('panel96_99_weyl_roster'),d9('panel96_99_weyl_roster_tail')]
        additional=[(fp,A.load(fp)) for fp in new_bases if fp.is_file()]
        rd=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader
        packs={}
        def read_group(k):
            nonlocal stage
            stage=('new literal disjoint transpose',k)
            typ,h,l,j=k[:4]
            md=k[4] if len(k)==5 else 'direct'
            grp=[q for q in tops+piv if q[:3]==k[:3] and q[4:]==k[4:]]
            vv=weyl
            if typ=='weyl':
                if h=='41000':
                    b,nu,old=restore(f)
                    ff,lo,_,n=rd.high('symmetric_traceless',h)
                    assert n['E']==old['reused_left_highest']
                elif h=='42000':
                    b=native(f,bs);nu=bs['norms']
                    ff,lo,_,n=rd.high('symmetric_traceless',h)
                    assert n['E']==bs['left']['reused']
                elif h=='40000':
                    ff,lo,b,n=rd.high('weyl',h)
                    nu=[4125]
                elif any(z['highest']==h for z in pr['new_bindings']):
                    hh,lo,b,nu=rebind(f,rd,pr,h)
                else:
                    fp,pr2=next((fp,z) for fp,z in additional if any(b['highest']==h for b in z['new_bindings']))
                    hh,lo,b,nu=rebind(f,rd,pr2,h,binding_stem=fp)
                f0=f
            else:
                f0,lo,b,n=rd.high(typ,h)
                vv=bivector_weyl
                nu=n['copy_normalization']['unit_norms']
                assert typ=='two_form' and md=='full'
            H0=tuple(map(int,h))
            assert all(projection_form(f0,b[q[3]],vv(f0,b[q[3]]))==nu[q[3]] for q in grp)
            pk=(typ,md)
            if pk not in packs:packs[pk]=N.E.packets(f0,wl) if md=='direct' else Q.packets(f0,True,wl)+Q.packets(f0,False,wl)
            p0=packs[pk]
            g=dict(ids=grp,native_norms=[nu[q[3]] for q in grp],cells=[])
            out['dual_groups'].append(g);save()
            for i,r in enumerate(rows):
                use=[q for q in grp if r not in raw.get(q,{})]
                if not use:continue
                a=dict(row=r,ids=use);g['cells'].append(a)
                sub=[(0,*t) for k,*t in p0 if k==i]
                measure(f0,sub,[1],H0,lo[l],[b[q[3]] for q in use],[nu[q[3]] for q in use],
                        use,a,save,x.out.with_name(x.out.stem+f'-{typ}-{h}-left{l}-{md}-row{r}-dots.json'),
                        weyl_form=vv)
                if 'values' not in a:raise RuntimeError((a['row'],a.get('blocker')))
                for q,v in zip(use,a['values'],strict=True):raw.setdefault(q,{})[r]=v
                save()
        # These are precisely the new-row values; no legacy cell is read.
        panel=Panel(words,start,start+4,raw,cp)
        for k in tops+piv:
            if all(i in raw.get(k,{}) for i in rows):continue
            if k[0]=='weyl' or (k[0]=='two_form' and len(k)==5 and k[4]=='full'):
                read_group(k)
            else:
                stage=('carried column only on fresh rows',k)
                panel.read_indices(k,rows)
        R=np.array([[raw[k][j] for j in rows] for k in tops],dtype=np.int64).T
        K=np.array([[raw[k][j] for j in rows] for k in piv],dtype=np.int64).T
        C=(K-R@T)%P
        L=C@Q.T.inverse(H)%P
        y0=(R@np.array(p['btop'])+K@np.array(p['kernel_coefficients']))%P
        r=(y[start:start+4]-y0)%P
        out.update(old_witness=y0.tolist(),target=y[start:start+4].tolist(),
                   projected_residual=r.tolist(),old_cross=C.tolist(),prefix_eliminator=L.tolist())
        out[f'all_{start}_old_crosses_verified']=True
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
