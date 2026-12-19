"""Coefficientwise audit of the opposite spin lift on the archived ordinary 11D data."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import prod
from pathlib import Path
import json
import numpy as np
from p05_full32_ordinary_unramified_smith import chart_gauge

ROOT = Path(__file__).resolve().parents[2]
P05 = ROOT/'docs/11d-offshell-work/P05'


def run():
    layouts = json.loads((P05.parent/'P00/legacy-layouts.json').read_text())['formats']
    pins = {}
    def array(key, index, shape, dtype):
        layout=layouts[key]
        path=ROOT/layout['path']
        if key not in pins:
            with path.open('rb') as f:
                from hashlib import file_digest
                pins[key]=file_digest(f,'sha256').hexdigest()
            assert pins[key] == layout['sha256']
        spec=layout['arrays'][index]
        assert spec['elements']==prod(shape)
        return np.memmap(path,dtype,mode='r',offset=spec['offset'],shape=shape)
    g=array('H1760MJ1',2,(11,32,32),'i1').astype('int64')
    T=g[0]@g[1]
    t=T.diagonal()
    assert np.array_equal(T,np.diag(t)) and sorted(t)==[-1]*16+[1]*16
    v=np.array([-1,-1]+[1]*9)
    assert np.array_equal(T@T,np.eye(32))
    assert all(np.array_equal(T@a@T,sg*a) for a,sg in zip(g,v))
    # S=iT is in the complex spin group: exp(i*pi*T/2)=iT.
    # Translation Gram at the two trait coefficients (p0,p1) in the charge frame.
    for h in (np.eye(32,dtype=int)+T,np.eye(32,dtype=int)-T):
        assert np.array_equal(-T.T@h@T,-h)
    ax=range(11)
    metric=list(combinations_with_replacement(ax,2))
    form=list(combinations(ax,3))
    b=np.array([prod(v[j] for j in k) for k in metric+form])
    f=np.kron(v,t)
    bf=array('QGAUGEP1',0,(32,231,352),'<i4')
    a,i,j=np.nonzero(bf)
    assert np.all(b[i]*t[a]*f[j]==-1)
    counts={'BF':len(a),'FB':0,'KB':0,'KF':0}
    fb=array('QGAUGEP1',1,(11,32,352,231),'<i4')
    for mu in ax:
        a,i,j=np.nonzero(fb[mu])
        assert np.all(f[i]*t[a]*v[mu]*b[j]==1)
        counts['FB']+=len(a)
    kb=array('EQSUSYP1',0,(66,232,232),'<i2')
    for M,(mu,nu) in zip(kb,metric):
        i,j=np.nonzero(M[:231,:231])
        assert np.all(b[i]*b[j]*v[mu]*v[nu]==1)
        counts['KB']+=len(i)
    kf=array('EQSUSYP1',1,(11,352,352),'<i2')
    for mu,M in enumerate(kf):
        i,j=np.nonzero(M)
        assert np.all((-f[i]*f[j])*v[mu]==1)
        counts['KF']+=len(i)
    # Both trait coefficients are reversed. The parameter and field spin
    # phases agree in each gauge sector (i in the spinor sector).
    gauge, omit, params, keep=chart_gauge()
    src=(v,np.array([v[j]*v[k] for j,k in combinations(ax,2)]),t)
    dst=(b[:66],b[66:],f)
    checks=[]
    for blocks in gauge:
        for M,u,w in zip(blocks,src,dst):
            i,j=np.nonzero(M)
            assert np.all(w[i]*u[j]==-1)
            checks.append(len(i))
    for ix,w in zip(keep,dst):
        assert np.all(np.abs(w[ix])==1)
    smith=(P05/'p05_full32_ordinary_unramified_smith-20261203.json').read_bytes()
    assert sha256(smith).hexdigest()=='6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0'
    assert json.loads(smith)['determinant_order_in_delta']==256
    return dict(inputs_sha256=pins,ordinary_smith_sha256=sha256(smith).hexdigest(),
        vector_reversal_axes=[0,1],spinor_lift="i gamma0 gamma1",
        pulled_back_negative_label_phases=["-i (active)","+i (radical)"],
        nonzero_polynomial_entries_checked=counts,
        nonzero_gauge_entries_3_sectors_per_trait_coefficient=checks,
        ordinary_free_gauge_chart_dimensions=[len(ix) for ix in keep],
        scope="Constant opposite boost on actual ordinary raw tensors, charge maps, gauge quotient and dual sources. No claim that ordinary charges close strictly before Euler reduction, or that an unspecified auxiliary lattice has this transport.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
