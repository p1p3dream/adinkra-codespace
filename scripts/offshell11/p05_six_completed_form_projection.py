"""Does the external two-form projection preserve the limiting physical blocks?"""
import json
from hashlib import sha256
from p05_doublet_pair_transport import (
    Data, UNIT, MTR, EXT, ROOT, point, rank, s, zero, waves, second_copy,
    back_rotated_charges, only_span)
from p05_doublet_gauge_spin32 import linear


def main():
    archive=ROOT/'docs/11d-offshell-work/P05/p05_doublet_pair_transport-20261202.json'
    h=sha256(archive.read_bytes()).hexdigest()
    assert h=='bad45f427836c78c03e0cff984cff6558d2f78bf751e943344064607cd481792'
    D=Data(); gs=D.gauge_coefficients(); p=point(1,1,0)
    F,_,B,Y,*_=waves(D,p,*gs,[UNIT[:,i] for i in range(11)])
    _,B2,Y2=second_copy(D,F)
    bf,fb,_=back_rotated_charges(D,F)
    ab=F.bf[:4]+bf[4:]; af=F.fb[:4]+fb[4:]
    def complete(X,U):
        for _ in range(3):
            X,U=only_span([X]+[a*U for a in ab]),only_span([U]+[f*X for f in af])
        assert X.cols==U.cols==16
        assert only_span([X]+[a*U for a in ab]).cols==16
        return X,U
    (C,U),(C2,U2)=complete(B,Y),complete(B2,Y2)
    # Retain old three-form components with two external indices (0..4).
    diag=[0]*len(MTR)+[int(sum(i<5 for i in a)==2) for a in EXT[3]]
    P=s.diag(*diag)
    T=D.basisB.coordinates(P*D.B)
    G=linear(gs[0],p)
    assert rank(G.row_join(T*G))==rank(G)
    assert zero(F.redB*T-T*F.redB) and zero(T*T-T)
    def test(X):
        V=T*X
        assert zero(F.kb*X) and zero(F.kb*V) and zero(F.redB*X-X)
        n=rank(X); aug=rank(X.row_join(V))
        return dict(dimension=n,twoform_projection_rank=rank(V),
                    other_projection_rank=rank(X-V),adjoined_rank=aug,
                    independent_missing_directions=aug-n)
    cases={name:test(X) for name,X in [('seed_1',B),('seed_2',B2),('bare_pair',B.row_join(B2)),
                               ('completed_1',C),('completed_2',C2),('completed_pair',C.row_join(C2))]}
    assert cases['seed_1']['independent_missing_directions']==3
    assert cases['completed_pair']['independent_missing_directions']==0
    def joint_closure(X,U):
        history=[[X.cols,U.cols]]
        for _ in range(65):
            A=only_span([X,T*X]+[b*U for b in ab])
            V=only_span([U]+[f*X for f in af])
            if (A.cols,V.cols)==(X.cols,U.cols):return history
            X,U=A,V
            assert zero(F.kb*X) and zero(F.kf*U)
            history.append([X.cols,U.cols])
        raise AssertionError("no stationary span")
    history=[joint_closure(C,U),joint_closure(C2,U2)]
    print(json.dumps(dict(schema='p05-completed-form-projection-v1',input_sha256=h,
                          scope='reference wave in the regular untilted limit, external degree projector',
                          cases=cases,simultaneous_charge_and_projection_closure=history),indent=2))
if __name__=='__main__':main()
