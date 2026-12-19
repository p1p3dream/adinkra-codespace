"""Compare the complete geometric transverse triplet times four radical labels, one root."""
import json
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,product
from p05_omega_native_charge_anchor import native,flatten
from p05_six_hyper_slice import ROOT,formats,bound,s,join,sparse,zero,np,coordinates,serial

def main():
    frame,first,_,vec,_=native()
    u=lambda n:s.eye(11)[:,n]
    z=u(5)+s.I*u(6);w=u(9)-s.I*u(10)
    sym=list(combinations_with_replacement(range(11),2)); tri=list(combinations(range(11),3))
    def metric(v):return s.Matrix([v[a]*v[b] for a,b in sym]+[0]*165)
    def form(v):
        m=join([v,z,w])
        return s.Matrix([0]*66+[m[list(t),:].det() for t in tri])
    reduced_h=[(i,i) for i in range(2,10)]+list(combinations(range(2,11),2))
    rr=[sym.index(t) for t in reduced_h]+[66+tri.index(t) for t in combinations(range(2,11),3)]
    b=form(u(7)); h=metric(z); hb=metric(w); b8=form(u(8))
    inputs={'H':h,'metric_w_squared':hb,'b8':b8}
    q=[s.eye(8)[:,i] for i in range(8)]
    labels=[[(j,int(c)) for (j,_),c in frame.E[:,i].todok().items()] for i in range(8)]
    blob=(ROOT/'results/physical_null_susy_closure_v1/device_report.json.bin').read_bytes()
    assert sha256(blob).hexdigest()=='69891cf1e52815a03b0140617985204440de16c8b6acbf8e1d6a9b8b774482a6'
    raw=np.frombuffer(blob,dtype='<i4',offset=8,count=2*32*128*128).reshape(2,32,128,128)
    bf,fb=[[sparse(sum(c*m[j] for j,c in label))/den for label in labels[:4]] for m,den in zip(raw,[1,6])]
    waves=[b[rr,:]]; tt=[s.zeros(2)]
    for i,j in product(range(4),repeat=2):
        waves.append(bf[j]*(fb[i]*b[rr,:]))
        mat=frame.double_b(q[i],q[j]);tt.append((mat+mat.T)/2)
    W=join(waves);idx=list(W.rref()[1]); assert len(idx)==4
    W0=W[:,idx]
    def trip(x):
        cc=coordinates(W0,x)
        return sum((tt[k]*c for k,c in zip(idx,cc)),s.zeros(2)).applyfunc(s.expand)
    assert all(trip(v)==t for v,t in zip(waves,tt))
    t={k:trip(v[rr,:]) for k,v in inputs.items()}
    assert t['H']==first and join([m.reshape(4,1) for m in t.values()]).rank()==3
    # Fix outgoing map at zero tilt. No transverse derivative matrix used above.
    path=bound('QGAUGEP1')
    old=np.memmap(path,dtype='<i4',mode='r',offset=formats['QGAUGEP1']['arrays'][1]['offset'],shape=(11,32,352,231))
    def lin(p):
        return [sparse(sum(c*sum(old[a,j] for a in p) for j,c in label))/6 for label in labels]
    base=lin((0,1)); v2=form(u(2))
    phys=join([(a*v2)[64:,:] for a in base[:4]])
    assert phys.rank()==4
    native_out=lambda y:phys*coordinates(vec[2],y)
    assert zero(native_out(vec[3])-join([(a*form(u(3)))[64:,:] for a in base[:4]]))
    deriv=lin((7,));result={};measured=[];predicted=[]
    for k,v in inputs.items():
        targets=[];fits=[];nn=[]
        for r in range(4,8):
            old0=base[r]*v
            # Along p=(1,1,...,dq,...), C_0i=p0 psi_i-p_i psi_0.
            # Pure gauge base output need not have psi_0=0.
            assert zero(old0[64:,:])
            ds=(deriv[r]*v)[64:,:]
            ds[(7-2)*32:(7-1)*32,0]-=old0[:32,0]
            y=flatten(frame.auxiliary_response(q[r],t[k]))
            f=native_out(y).applyfunc(s.expand)
            fits.append(f);targets.append(ds)
            nn.append(sum(x!=0 for x in ds))
        D=join(targets);Y=join(fits);measured.extend(targets);predicted.extend(fits)
        result[k]=dict(triplet=serial(t[k]),ordinary_nonzero_rows_by_charge=nn,
                       input_curvature_rank=D.rank(),residual_rank=(D-Y).rank())
    D=join(measured);Y=join(predicted)
    assert zero(D-Y) and D.rank()==(D+Y).rank()==4
    # The SU(2) highest weight +2 has three metric scalars and five form
    # entries in the transverse nine-space. Test its full finite-tilt orbit, not
    # just the linear coefficient above. x7 labels in this part are rotated-back.
    sigma=z*w.T+w*z.T
    ss=s.Matrix([sigma[a,b] for a,b in sym]+[0]*165)
    Root=join([v[rr,:] for v in (h,hb,ss,*(form(u(i)) for i in (2,3,4,7,8)))])
    Psi=fb[0]*Root
    assert Root.rank()==Psi.rank()==8
    G=list(map(sparse,np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=11*1024,offset=16392).reshape(11,32,32)))
    rot=G[1]*G[7]
    def representation(vv):
        r0=list(Root.T.rref()[1]);r1=list(Psi.T.rref()[1])
        a0=Root[r0,:].inv();a1=Psi[r1,:].inv()
        ops=[]
        for i in range(8):
            pairs=[sparse(sum(int(w)*m[j] for (j,_),w in vv[:,i].todok().items())) for m in raw]
            x=pairs[0]*Psi;y=pairs[1]*Root/6
            a=a0*x[r0,:];b=a1*y[r1,:]
            assert zero(Root*a-x) and zero(Psi*b-y)
            ops.append(s.zeros(8).row_join(a).col_join(b.row_join(s.zeros(8))))
        return ops
    q0=representation(frame.E); q1=representation(rot*frame.E)
    eye=s.eye(16)
    for i,j in product(range(8),repeat=2):
        assert zero(q0[i]*q0[j]+q0[j]*q0[i]-16*int(i==j and i<4)*eye)
        assert zero(q1[i]*q1[j]+q1[j]*q1[i]-16*int(i==j and i>=4)*eye)
        assert zero(q0[i]*q1[j]+q1[j]*q0[i]+q0[j]*q1[i]+q1[i]*q0[j])
    sector=dict(boson_dim=Root.rank(),fermion_dim=Psi.rank(),annihilator_at_slice=4,
        anticommutators_in_t='checked t^0,t^1,t^2 for all 64 ordered charge pairs',
        scope='ordinary physical highest SU(2) root only: one 6D Maxwell and four scalars in bosonic wave content')
    print(json.dumps(dict(schema='p05-three-transverse-inputs-four-radical-charges-v1',inputs=result,
        ordinary_finite_tilt_root=sector,rows=288,columns=12,zero_residual=zero(D-Y),ordinary_rank=D.rank(),candidate_rank=Y.rank(),
        wrong_auxiliary_sign_residual_rank=(D+Y).rank(),scope='one complex root, linear in p7; auxiliary eliminated'),indent=2))
if __name__=='__main__':main()
