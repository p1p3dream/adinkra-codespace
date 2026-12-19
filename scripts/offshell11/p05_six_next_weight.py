"""Branch the full physical tilt orbit and test whether a spin-3/2 partner is required."""
from p05_six_tilt_orbit import first_plane,Span,cw
from p05_six_hyper_slice import np,ROOT
from hashlib import sha256
import json

def main():
    f=ROOT/'results/physical_null_graviton_arrow_v1/device_report.json.bin'
    blob=f.read_bytes();assert sha256(blob).hexdigest()=='b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378'
    R=np.frombuffer(blob,dtype='<i4',count=583*256,offset=8+(32*16+16)*4).reshape(583,256)
    amps=R[231+2*32:231+5*32,128:].astype(np.int64)
    dims={}; rank32={}
    for k in range(3):
        even,odd,hist,g=first_plane(k)
        dims[k]=[len(even.p),len(odd.p)]
        # External spin is Spin(3) on screen axes 2,3,4. Remove gamma trace
        # on these three slots only: 3 times the spin-3/2 projector.
        G=np.vstack([np.array(g[a],dtype=np.int64) for a in (2,3,4)])
        pi=3*np.eye(96,dtype=np.int64)-G@G.T
        assert np.array_equal(pi@pi,3*pi) and not (G.T@pi).any()
        L=pi@amps
        pr=Span()
        for v in odd.p.values():
            x=np.zeros(128,dtype=np.int64)
            for i,c in v.items():x[i]=c
            assert int(abs(x).max())*int(abs(L).max())*128<2**55
            pr.add(cw(L@x))
        rank32[k]=len(pr.p)
    assert sum(v[0] for v in dims.values())==104 and all(e==f for e,f in dims.values())
    # Nonzero weights occur in conjugate pairs; spin-one also has a weight zero.
    assert rank32=={0:0,1:16,2:0} and dims=={0:[24,24],1:[64,64],2:[16,16]}
    ev=lambda k:dims[k][0]
    assert ev(1)%2==ev(2)%2==0
    mult={'triplet':ev(2)//2,'doublet':ev(1)//2,'singlet':ev(0)-ev(2)//2}
    print(json.dumps(dict(schema='p05-104-physical-su2-sectors-v1',
        parity_dims_by_absolute_weight=dims,su2_multiplicities_per_parity=mult,
        external_spin_three_halves_projection_rank_by_absolute_weight=rank32,
        spin='external spatial Spin(3), acting on 2,3,4 and commuting with the tilt',
        scope='ordinary rotation-transported one-plane physical orbit, not an off-shell lift'),indent=2))
if __name__=='__main__':main()
