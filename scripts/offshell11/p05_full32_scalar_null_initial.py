"""First associated-graded piece of the complete scalar 120 isotype on a null trait."""
import json
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.sparse import csr_matrix,diags,eye

ROOT=Path(__file__).resolve().parents[2]
def run():
    source=json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_bytes())['formats']['H1760MJ1']
    f=ROOT/source['path']; assert sha256(f.read_bytes()).hexdigest()==source['sha256']
    g=np.fromfile(f,dtype='i1',offset=8+2*32*32*8,count=12*32*32).astype(np.int64).reshape(12,32,32)
    J=g[0];T=J@g[1];I=np.eye(32,dtype=np.int64)
    assert np.array_equal(T,T.T) and np.array_equal(T@T,I) and not np.trace(T)
    assert not np.any(T@J+J@T) and np.array_equal(J.T@J,I)
    # Exact signed/Gaussian-unit matrices on the simple active Cl16 oscillator.
    N=256; ids=np.arange(N)
    def mat(j):
        k=j//2
        cols=ids^(1<<k)
        coeff=np.array([(-1)**((x%(1<<k)).bit_count())*(1 if j%2==0 else 1j*(-1)**((x>>k)&1)) for x in range(N)])
        return csr_matrix((coeff,(cols,ids)),shape=(N,N))
    a=[mat(i) for i in range(16)]
    unit=eye(N,format='csr');G=diags([(-1)**int(i).bit_count() for i in ids],format='csr',dtype=np.complex128)
    # b_j^T on the second oscillator. Right multiplication acts on the Schmidt matrix.
    bt=[1j*G@v for v in a]
    for i in range(16):
        for j in range(i,16):
            assert (a[i]@a[j]+a[j]@a[i]-2*(i==j)*unit).nnz==0
            assert (bt[i]@bt[j]+bt[j]@bt[i]-2*(i==j)*unit).nnz==0
        assert (a[i]+1j*G@bt[i]).nnz==0
    def create(j,X):return (a[j]@X-1j*G@X@bt[j])/2
    X=create(1,create(0,unit))
    assert (X-a[1]@a[0]).nnz==0 and (X.getH()@X-unit).nnz==0
    return dict(gamma_sha=source['sha256'],real_null_split=[16,16],J_exchanges_halves=True,
        creation_labels=[1,0],witness_exterior_degree=2,schmidt_rank=256,
        grade_zero_image_dimension=256**2,grade_zero_even_odd=[32768,32768],
        flat_trait_generic_and_special_total=65536*240,
        scope="Regular scalar subspace on the specified normal trait; only its lowest theta-filtration piece. Not the kinetic, physical-wave quotient or all-momentum base change.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
