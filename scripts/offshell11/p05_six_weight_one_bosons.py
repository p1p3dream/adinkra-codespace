"""Complete bosonic quadratic target on signed stabilizer weight +1; raw Euler normalization."""
from itertools import combinations,combinations_with_replacement
import json
from p05_six_hyper_slice import s,np,bound,formats,join,sparse,zero

def main():
    axes=(0,1,2,3,4,7);eye=s.eye(11);e=lambda i:eye[:,i]
    z=e(5)+s.I*e(6);w=e(9)-s.I*e(10)
    sym=list(combinations_with_replacement(range(11),2));tri=list(combinations(range(11),3))
    def form(*vs):
        m=join(vs)
        return s.SparseMatrix([0]*66+[m[list(t),:].det() for t in tri])
    def met(a,v):
        m=e(a)*v.T+v*e(a).T
        return s.SparseMatrix([m[i,j] for i,j in sym]+[0]*165)
    cols=[]
    for v,m in [(z,z.conjugate()),(w,w.conjugate())]:
        cols.extend(met(a,v) for a in axes);cols.append(met(8,v))
        cols.extend(form(e(a),e(b),v) for a,b in combinations(axes,2))
        cols.extend(form(e(a),e(8),v) for a in axes);cols.append(form(z,w,m))
    U=join(cols)
    weights=s.diag(*([1 if i==j else 2 for i,j in sym]+[1]*165))
    W=weights*U; gram=U.H*W
    assert gram.is_diagonal() and all(gram[i,i] for i in range(58))
    lift=W*gram.inv()
    def exterior(k,p):
        rows=list(combinations(range(6),k+1)); cols=list(combinations(range(6),k))
        d=s.MutableSparseMatrix.zeros(len(rows),len(cols))
        for i,t in enumerate(rows):
            for j,a in enumerate(t): d[i,cols.index(t[:j]+t[j+1:])]=(-1)**j*p[a]
        return d
    def kin(k,p):
        d=exterior(k,p);M=s.diag(*[-1 if 0 in t else 1 for t in combinations(range(6),k+1)])
        return d.T*M*d
    def block(p):
        K0,K1,K2=(kin(k,p) for k in range(3))
        part=s.diag(4*K1,4*K0,4*K2,4*K1,16*K0)
        return s.diag(part,part)
    f=bound('EQSUSYP1');off=formats['EQSUSYP1']['arrays'][0]['offset']
    kb=np.memmap(f,dtype='<i2',mode='r',offset=off,shape=(66,232,232))
    for i,j in combinations_with_replacement(range(6),2):
        x,y=s.eye(6)[:,i],s.eye(6)[:,j]
        target=block(x) if i==j else block(x+y)-block(x)-block(y)
        a=kb[sym.index((axes[i],axes[j])),:231,:231].astype(np.int64);a[66:]*=2
        out=sparse(a)*U
        assert zero(U.H*out-target),(i,j)
        assert zero(out-lift*target),(i,j,'ambient')
    shell=s.Matrix([5,3,0,0,0,4]);off_shell=s.Matrix([6,3,0,0,0,4])
    assert block(shell).rank()==12 and block(off_shell).rank()==44
    # On the untilted slice keep external Spin(3) torus weight 2J3 and
    # internal stabilizer weight. Work on physical reps, not gauge potentials.
    from collections import Counter
    W=[(2,0),(-2,0)]+[(0,0)]*3+[(0,1)]*2+[(0,-1)]*2
    spin=[(k,j) for k in (-1,1) for j in [0]*4+[1]*2+[-1]*2]
    def restricted(words):
        return Counter(sum(a for a,b in t) for t in words if sum(b for a,b in t)==1)
    B=restricted(combinations_with_replacement(W,2))+restricted(combinations(W,3))
    # The symmetric trace is a weight-zero singlet, absent here.
    F=restricted([(x,y) for x in W for y in spin])-restricted([(x,) for x in spin])
    def irreps(v):
        return {i:v[i]-v[i+2] for i in range(5) if v[i]!=v[i+2]}
    br,fr=irreps(B),irreps(F)
    assert br=={0:8,2:8} and fr=={1:12,3:2}
    print(json.dumps(dict(schema='p05-signed-weight-one-boson-euler-v1',axes=axes,
        independent_flavours=2,fields_per_flavour=['metric vector','metric scalar','unconstrained two-form','three-form vector','internal scalar'],
        raw_weights_per_flavour=[4,4,4,4,16],coefficient_matrices_checked=21,field_columns=58,
        ambient_equation_rows_checked=231,nonnull_rank=44,nonzero_null_rank=12,boson_gauge_rank=14,
        physical_modes=32,slice_external_spin_multiplicities_twice_spin=dict(bosons=br,fermions=fr),source_sha256=formats['EQSUSYP1']['sha256']),indent=2))
if __name__=='__main__':main()
