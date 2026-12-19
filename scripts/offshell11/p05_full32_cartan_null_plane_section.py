"""Check the constant section on a spanning set of transverse trace-free data."""
import struct
import numpy as np
import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as frame

g = (2*np.array(struct.unpack_from('<11264h', frame.GAMMA.read_bytes(), 72),
                dtype=np.int64)).reshape(11,32,32).transpose(0,2,1)
eta = frame.ETA
metric = [4]+[2]*10
I = np.eye(32, dtype=np.int64)
T = [i for i in range(11) if i not in (1,6)]
assert eta[1]==6 and eta[6]==1
# Physical k=word 1, b=-word 6, so k.b=-2. Components here are upper vector indices.
m = -2
for j in T:
    # 36 times the transverse gamma-traceless projector, applied to the j-th spin block.
    u = {a: (36*I if a==j else 0*I) - (4//metric[a])*(g[eta[a]]@g[j]) for a in T}
    assert not np.any(sum(g[a]@u[a] for a in T))
    u.update({1:0*I,6:0*I})
    v = {a:-g[6]@u[a] for a in T}
    def h(a,c): # 28*m times the proposed section
        z=28*((-int(a==6))*u[c]+int(c==6)*u[a])
        if a in T and c in T:
            z=z-(4//metric[a])*(g[eta[a]]@v[c])+(4//metric[c])*(g[eta[c]]@v[a])
        return z
    for c in range(11):
        assert not np.any(sum(g[a]@h(a,c) for a in range(11)))
        assert np.array_equal(2*h(6,c),28*m*u[c])
        assert not np.any(h(1,c))
print('All 288 projected input columns: gamma trace 0, i_k h=u, i_b h=0.')
