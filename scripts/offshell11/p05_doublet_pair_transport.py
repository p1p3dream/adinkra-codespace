"""Physical single-module normal crossing and minimal finite-tilt pair orbit."""
from hashlib import sha256
import json

from p05_doublet_gauge_spin32 import Data, Lift, ROOT, UNIT, MTR, EXT, I, eye, Z, bound, formats, join, np, point, rank, rows, s, sparse, zero
from p05_doublet_untilted_gravitino import independent, waves


def only_span(phis):
    return independent(join(phis))


def second_copy(D,F):
    j0,j1,j2=(D.g[i]*D.g[i+1] for i in (5,7,9))
    E=join((j0-I*eye(32)).col_join(j1-I*eye(32)).col_join(j2+I*eye(32)).col_join(F.slash).nullspace())
    assert E.cols==2
    T=join([D.g[i]*E for i in (2,3,4)])
    Q=join(T.nullspace())
    raw=s.kronecker_product(UNIT[:,[2,3,4]],E)*Q
    psi=D.basisF.coordinates(raw)
    assert psi.cols==4 and zero(F.kf*psi) and zero(F.redF*psi-psi)
    bos=only_span([b*psi for b in F.bf])
    odd=only_span([psi]+[f*bos for f in F.fb])
    assert [bos.cols,odd.cols,rank(F.cur*odd)]==[6,6,4]
    B=Lift(bos); Y=Lift(odd)
    for b,f in zip(F.bf,F.fb):
        B.coordinates(b*odd)
        Y.coordinates(f*bos)
    return psi,bos,odd


def paired_normal(D, res, psi, odd):
    """No pairing fit. Use the negative-root conjugate waves and literal normal."""
    F,psi1,B,Y,*_=res
    # In the declared z1 copy, fix both physical vector polarizations
    # from the existing h,A,T convention rather than diagonalizing K.
    z=UNIT[:,5]+I*UNIT[:,6]
    zw=[UNIT[:,7]-I*UNIT[:,8],UNIT[:,9]-I*UNIT[:,10]]
    from p05_doublet_gauge_spin32 import tens, met
    B1=[]
    for i,j,k in ((2,3,4),(3,4,2),(4,2,3)):
        e=UNIT[:,i]
        h=met(e*z.T+z*e.T).col_join(Z(165,1))
        a=Z(66,1).col_join(tens([e,*zw]))
        t=Z(66,1).col_join(tens([UNIT[:,j],UNIT[:,k],z]))
        B1.append((a,I*h+t))
    V=join([a for a,b in B1]+[b for a,b in B1])
    Lift(D.B*B).coordinates(V)
    # p0=1+s, p1=1 at q=0. Form rows carry the archive's missing
    # factor 2 before comparing with the physical scalar -1/4 overall.
    db=2*D.kb[(0,0)]+D.kb[(0,1)]
    n=(V.conjugate().T*s.diag(eye(66),2*eye(165))*db*D.basisB.coordinates(V))*(-s.Rational(1,4))
    assert n==4*eye(6)
    # Opposite-root Grassmann pair is an ordinary transpose between
    # the chosen conjugate negative-root and positive-root waves.
    def Fnormal(psi,odd):
        kernel=join((F.cur*odd).nullspace())
        assert kernel.cols==2
        W=psi.row_join(odd*kernel)
        assert W.cols==6 and rank(W)==6
        V=D.F*W
        h=V.conjugate().T*D.kf[0]*W
        rr=[rank(h[:4,:4]),rank(h[4:,4:]),rank(h)]
        assert rr==[4,2,6] and zero(h[:4,4:]) and zero(h[4:,:4])
        return rr,W
    ra,W=Fnormal(psi1,Y); rb,Wb=Fnormal(psi,odd)
    assert zero((D.F*W).conjugate().T*D.kf[0]*Wb)
    assert zero((D.F*Wb).conjugate().T*D.kf[0]*W)
    return dict(negative_root_modes='conjugated at negative reference momentum',
                primary_boson_normal_symbol='4 I_6 under the earlier -1/4 action convention',
                fermion_normal_ranks_spin32_spinhalf_total=[ra,rb],cross_copy_fermion_normal='zero',
                fermion_scope='normal crossing rank, not a real positivity or independent source calibration')


def orbit_normal_pairing(D,b1,f1,b2,f2):
    db=s.diag(eye(66),2*eye(165))*(2*D.kb[(0,0)]+D.kb[(0,1)])
    df=D.kf[0]
    out={}
    for name,(v,w,U,K) in {'boson':(b1,b2,D.B,db),'fermion':(f1,f2,D.F,df)}.items():
        z=[v,w]
        rr=[[rank((U*x).conjugate().T*K*y) for y in z] for x in z]
        assert rr[0][0]==rr[1][1]==16
        out[name]=rr
    return out


def back_rotated_charges(D,F):
    rot=D.g[1]*D.g[7]
    assert zero(rot**2+eye(32))
    CGram=D.C*F.slash
    assert zero(rot.T*CGram+CGram*rot-2*D.C*D.g[7])
    probes=rot*D.E
    q=D.E[:,:4].row_join(probes[:,4:8])
    norm=q.T*CGram*q
    assert norm==8*eye(8)
    assert zero(CGram*D.E[:,4:8]) and zero(CGram*rot*D.E[:,:4])
    a=formats['QGAUGEP1']['arrays']; f=bound('QGAUGEP1')
    b=np.memmap(f,dtype='<i4',offset=a[0]['offset'],mode='r',shape=(32,231,352))
    c=np.memmap(f,dtype='<i4',offset=a[1]['offset'],mode='r',shape=(11,32,352,231))
    rb,rf=rows(D.B),rows(D.F)
    bf=[]; fb=[]
    for j in range(8):
        ls=[(int(r),int(h)) for (r,_),h in probes[:,j].todok().items()]
        y=sparse(sum(h*b[r][:,rf] for r,h in ls))*D.F[rf,:]
        z=sparse(sum(h*(c[0,r][:,rb]+c[1,r][:,rb]) for r,h in ls))*D.B[rb,:]/6
        bf.append(F.redB*D.basisB.coordinates(y))
        fb.append(F.redF*D.basisF.coordinates(z))
    return bf,fb,norm


def wave_orbit(D,F,B,Y,moved):
    bf,fb,g=moved
    hist=[[B.cols,Y.cols]]; primary_exits=None
    broadB=F.bf[:4]+bf[4:8]; broadF=F.fb[:4]+fb[4:8]
    for layer in range(1,9):
        a=only_span([B]+[b*Y for b in broadB])
        h=only_span([Y]+[f*B for f in broadF])
        assert zero(F.kb*a) and zero(F.kf*h)
        hist.append([a.cols,h.cols])
        if layer==1:primary_exits=[a.cols-B.cols,h.cols-Y.cols]
        if [a.cols,h.cols]==[B.cols,Y.cols]:break
        B,Y=a,h
    else:raise AssertionError('no exact finite closure')
    assert primary_exits[0] and primary_exits[1]
    assert all(zero(b*Y) for b in F.bf[4:]+bf[:4])
    assert all(zero(f*B) for f in F.fb[4:]+fb[:4])
    bb=Lift(B); yy=Lift(Y)
    ab=[bb.coordinates(b*Y) for b in broadB]
    af=[yy.coordinates(f*B) for f in broadF]
    for j in range(8):
        for k in range(j,8):
            assert zero(ab[j]*af[k]+ab[k]*af[j]-2*g[j,k]*eye(B.cols))
            assert zero(af[j]*ab[k]+af[k]*ab[j]-2*g[j,k]*eye(Y.cols))
    # With p=e0+e1 the neutral external screen is exactly 2,3,4.
    # Raw weight +1 bosons with no screen index are scalars; all
    # others have spin one (there is no external spin-2 at this weight).
    scalar_rows=[i for i,v in enumerate(MTR+EXT[3]) if not set(v)&{2,3,4}]
    b0=rank((D.B*B)[scalar_rows,:]);b1=(B.cols-b0)//3
    assert b0+3*b1==B.cols
    f3=rank(F.cur*Y); f1=(Y.cols-f3)//2
    assert f3%4==0 and f3+2*f1==Y.cols
    n32=f3//4; nv=b1-2*n32;nh=(b0-nv)//2
    assert 2*nh+nv==b0 and 2*nv+nh+n32==f1
    return B,Y,dict(exact_transport_offsets='Q(t) pulled to reference uses E and t Gamma1Gamma7 E; nonzero t rescales four active generators',
                first_layer_leakage=primary_exits,closure_dimensions_each_layer=hist,
                parity_dims=[B.cols,Y.cols],physical_charge_pairs_checked_in_closed_orbit=36,
                two_inactive_quartets_annihilate_closed_orbit=True,
                external_spin_multiplicities={'boson_spin0':b0,'boson_spin1':b1,'fermion_spinhalf':f1,'fermion_spin32':n32},
                untilted_module_character={'gravitino':n32,'vector':nv,'minimal_hyper':nh},
                scope='minimal orbit of the rotation-transported pair, not arbitrary q-dependent seeds')


def main():
    D=Data();gb,gf,g2=D.gauge_coefficients()
    p=point(1,1,0); M=[UNIT[:,i] for i in range(11)]
    w=waves(D,p,gb,gf,g2,M);F,w32,B,Y,*rest=w
    psi,bos,odd=second_copy(D,F)
    b=B.row_join(bos);f=Y.row_join(odd)
    assert [rank(b),rank(f),rank(F.cur*f)]==[12,12,8]
    for e,v in ((B,Y),(bos,odd)):
        aa=Lift(e);ff=Lift(v)
        for qb,qf in zip(F.bf,F.fb):
            aa.coordinates(qb*v);ff.coordinates(qf*e)
    moved=back_rotated_charges(D,F)
    BB,FF,pp=wave_orbit(D,F,b,f,moved)
    b1,f1,m1=wave_orbit(D,F,B,Y,moved)
    b2,f2,m2=wave_orbit(D,F,bos,odd,moved)
    assert [BB.cols,FF.cols]==[32,32]
    assert [rank(b1.row_join(b2)),rank(f1.row_join(f2))]==[32,32]
    intersection=[b1.cols+b2.cols-BB.cols,f1.cols+f2.cols-FF.cols]
    doc=ROOT/'docs/11d-offshell-work/P05'
    sealed={
        'p05_doublet_untilted_gravitino-20261202.json':'b21de61929b1acdcbd18ff0a79850bedfd94833c70f466a0a13255d745699a6d',
        'six-gravitino-aux-floor-20261202.json':'9327829731815e30958e40522495cda7253f8aaed2f459a5034f3ed2bbcbc221',
    }
    assert all(sha256((doc/n).read_bytes()).hexdigest()==h for n,h in sealed.items())
    print(json.dumps(dict(schema='p05-gravitino-pair-physical-transport-v1',inputs=sealed,
        pair_cartan_spinor_eigensigns=['+--','++-'],old_timelike_fermion_quotient_count=40,
        wave_pair_only_untilted_dims=[12,12],single_physical_normal=paired_normal(D,w,psi,odd),
        minimal_finite_tilt_pair_orbit=pp,
        individual_finite_tilt_orbits=[m1,m2],intersection_dims_of_individual_orbits=intersection,
        orbit_normal_pairing_ranks=orbit_normal_pairing(D,b1,f1,b2,f2)),
        indent=2))

if __name__=='__main__':main()
