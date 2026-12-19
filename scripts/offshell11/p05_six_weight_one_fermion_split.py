"""Split the ordinary signed +1 wave symbol into a six-dimensional Rarita field and spinors."""
import json
from p05_six_hyper_slice import s,np,bound,formats,join,sparse,zero
I=s.I
def main():
    axes=(0,1,2,3,4,7); internal=(5,6,8,9,10); e=s.eye(11)
    gg=np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=12*1024,offset=16392).reshape(12,32,32)
    g=list(map(sparse,gg[:11])); C=sparse(gg[11]);sg=lambda i:-1 if i==0 else 1
    cart=(g[5]*g[6]-g[9]*g[10])/2
    S=join((cart-I*s.eye(32)).nullspace()); S0=join(cart.nullspace())
    kr=s.kronecker_product
    X=join([kr(e[:,a],S) for a in axes])
    u,v=e[:,5]+I*e[:,6],e[:,9]-I*e[:,10]
    Y=join([kr(e[:,8],S),kr(u,S0),kr(v,S0)])
    tr=sum((g[a]*Y[32*a:32*a+32,:] for a in internal),s.zeros(32,40))
    Y0=Y*join(tr.nullspace())
    assert (X.cols,Y0.cols,S.cols,tr.rank())==(48,32,8,8)
    T=sum((kr(e[:,a],g[a]*S/5) for a in internal),s.SparseMatrix.zeros(352,8))
    T-=sum((kr(e[:,a],sg(a)*g[a]*S/4) for a in axes),s.SparseMatrix.zeros(352,8))
    assert zero(sum((g[a]*T[32*a:32*a+32,:] for a in internal),s.zeros(32,8))-S)
    U=join([X,Y0,T]); assert U.rank()==88
    old=np.memmap(bound('EQSUSYP1'),dtype='<i2',mode='r',offset=formats['EQSUSYP1']['arrays'][1]['offset'],shape=(11,352,352))
    L=U*(U.H*U).inv()
    out={};ratios=[]
    for a in axes:
        v=sparse(old[a])*U;k=(U.H*v).applyfunc(s.expand);out[a]=k
        assert zero(v-L*k)
        def rs(m,n):
            if len(set((m,a,n)))!=3:return s.zeros(8)
            return S.H*C*g[m]*g[a]*g[n]*S
        R=s.Matrix.vstack(*[s.Matrix.hstack(*[rs(m,n) for n in axes]) for m in axes])
        spin=s.kronecker_product(s.eye(11),C*g[a])
        D=Y0.H*spin*Y0; d=S.H*C*g[a]*S
        ratio=next(k[80+i,80+j]/x for (i,j),x in d.todok().items() if x)
        assert zero(k-s.diag(R,D,ratio*d))
        ratios.append(str(s.simplify(ratio)))
    def ranks(p):
        k=sum((out[a]*v for a,v in p.items()),s.zeros(88))
        return [k[:48,:48].rank(),k[48:80,48:80].rank(),k[80:,80:].rank()]
    assert set(ratios)=={"9/20"} and ranks({0:1})==[40,32,8]
    expect=[28,16,4]
    for p in ({0:5,1:3,7:4},{0:13,1:5,7:-12}):assert ranks(p)==expect
    print(json.dumps(dict(schema='p05-weight-one-rarita-dirac-split-v1',axes=axes,internal_axes=internal,
        ext_trace_shift='-Gamma_lower_M / 4',internal_trace_insertion='Gamma_i / 5',
        coefficient_matrices_verified=6,ambient_equation_rows=352,block_dimensions=[48,32,8],
        relative_trace_kinetic=ratios[0],ranks_at_pure_time=[40,32,8],ranks_at_two_nonzero_tilts=expect,
        null_modes_after_spinor_gauge=[12,16,4],
        scope='ordinary six-axis symbol in one complex stabilizer weight; no auxiliary formulation'),indent=2))
if __name__=='__main__':main()
