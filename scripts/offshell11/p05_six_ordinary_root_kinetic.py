"""Pull back every ordinary Euler coefficient on the extremal root, before gauge fixing."""
import json
from itertools import combinations,combinations_with_replacement
from p05_six_hyper_slice import ROOT,s,np,bound,formats,sparse,join,zero

def main():
    path=bound('EQSUSYP1')
    kb=np.memmap(path,dtype='<i2',mode='r',offset=formats['EQSUSYP1']['arrays'][0]['offset'],shape=(66,232,232))
    axes=(0,1,2,3,4,7)
    eta=s.diag(-1,1,1,1,1,1);eye=s.eye(11);z=eye[:,5]+s.I*eye[:,6];w=eye[:,9]-s.I*eye[:,10]
    sym=list(combinations_with_replacement(range(11),2));tri=list(combinations(range(11),3))
    def form(i):
        m=join([eye[:,i],z,w])
        return s.SparseMatrix([0]*66+[m[list(t),:].det() for t in tri])
    def met(m):return s.SparseMatrix([m[a,b] for a,b in sym]+[0]*165)
    U=join([*(form(i) for i in axes),met(z*z.T),met(w*w.T),met(z*w.T+w*z.T),form(8)])
    # Metric-coordinate covectors have the independent-pair multiplicity.
    W=s.diag(*([1 if a==b else 2 for a,b in sym]+[1]*165))*U
    lift=W*(U.H*W).inv()
    def expected(x):
        v=eta*x;mass=(x.T*v)[0]
        return s.diag(8*(mass*eta-v*v.T),mass*s.diag(4,4,8,8))
    for i,j in combinations_with_replacement(range(6),2):
        x,y=s.eye(6)[:,i],s.eye(6)[:,j]
        target=expected(x) if i==j else expected(x+y)-expected(x)-expected(y)
        block=kb[sym.index((axes[i],axes[j])),:231,:231].astype('int64')
        block[66:]*=2  # Literal ordinary variational pairing, same as first-fermion receipt.
        out=sparse(block)*U
        assert zero(U.H*out-target)
        assert zero(out-lift*target) # no ambient equations lost in taking the pullback
    x=s.Matrix(s.symbols('p0:6'));K=expected(x);assert zero(K*x.col_join(s.zeros(4,1)))
    # At p=(5,3,0,0,0,4) the fifth-direction momentum and the tilt are both nonzero.
    null=s.Matrix([5,3,0,0,0,4]);non=s.Matrix([6,3,0,0,0,4])
    assert expected(null).rank()==1 and expected(non).rank()==9
    print(json.dumps(dict(schema='p05-ordinary-maximal-weight-boson-symbol-v1',
        source_hash=formats['EQSUSYP1']['sha256'],field_order=['a0','a1','a2','a3','a4','a7','H','w^2','sigma','b8'],
        symbol='diag(8*(s*eta-eta*p*p.T*eta),s*diag(4,4,8,8)); s=p.T*eta*p',
        momentum_coefficients_verified=21,ambient_equation_rows=231,field_columns=10,
        rank_nonnull=9,rank_at_nonzero_null=1,physical_nullity_after_one_gauge=8,
        normal_weights_on_unit_spatial_transverse_basis=[8,8,8,8,4,4,8,8]),indent=2))
if __name__=='__main__':main()
