"""Does the fixed native form-to-spinor variation descend to old null waves?"""
import json
from hashlib import sha256

from p05_doublet_dilatino_vector_candidate import bind
from p05_doublet_gauge_spin32 import (
    AXES, EXT, MTR, ROOT, Data, Fiber, Lift, Z, eye, join, linear, rank, s, simp, zero,
)
from p05_six_silent_one_form_exact import ns, piv


def sparse_col(x):
    return [[int(i),str(s.expand(v))] for (i,_),v in sorted(x.todok().items()) if s.expand(v)]


def bosonic_wave_basis(D, F):
    time_sec=F.redB[:,piv(F.redB)]
    B=time_sec*ns(simp(F.kb*time_sec))
    assert B.cols==32 and zero(F.kb*B) and F.redB*B==B
    # At the reference null, pick actual transverse tensors of the pinned
    # weight basis. This makes the relation witness readable in old indices.
    raw=MTR+EXT[3]
    cols=[j for j in range(D.B.cols)
          if all(0 not in raw[i] and 1 not in raw[i] for i,_ in D.B[:,j].todok())]
    C=eye(D.B.cols)[:,cols]
    assert C.cols==B.cols and zero(F.kb*C) and F.redB*C==C
    L=Lift(B); assert rank(L.coordinates(C))==32
    return C


def fermionic_wave_basis(F):
    W=F.redF[:,piv(F.redF)]
    Y=W*ns(simp(F.kf*W))
    assert Y.cols==32 and zero(F.kf*Y) and F.redF*Y==Y
    return Y


def evaluate(H,A):
    N=ns(H)
    r=rank(H); diff=rank(A*N)
    assert zero(H*N) and N.cols==H.cols-r and diff==rank(H.col_join(A))-r
    return dict(old_generated_rank=r, new_generated_rank=rank(A),
                augmented_rank=r+diff, rank_on_old_relations=diff, kernel_inclusion=diff==0),N


def relation(H,Q,A,DN,N,B,D,gf,F,k):
    # Pick a sparse pivot relation, then pin its first coefficient to one.
    opts=[N[:,j] for j in range(N.cols) if not zero(A*N[:,j])]
    assert opts
    n=min(opts,key=lambda x:(len(x.todok()),sum(j for j,_ in x.todok())))
    n=simp(n/next(v for j,v in sorted(n.todok().items())))
    y=simp(A*n); raw=simp(Q*n)
    g=linear(gf,k); gp=piv(g)
    gc=Lift(g[:,gp]).coordinates(raw)
    assert zero(H*n) and not zero(y) and zero(DN*y)
    assert raw==g[:,gp]*gc and zero(F.redF*raw)
    ptr=[]
    for i,v in sparse_col(n):
        j,i0=divmod(i,B.cols)
        x=B[:,i0]
        assert zero(F.kb*x) and F.redB*x==x
        z=simp(D.B*x)
        label=[]
        tt=MTR+EXT[3]
        for m,c in sparse_col(z):
            label.append([('h' if m<len(MTR) else 'C'),list(tt[m]),c])
        ptr.append(dict(charge_zero_based=j,basis_wave_zero_based=i0,coefficient=v,
                        literal_bosonic_components=label))
    return dict(terms=ptr,old_signed_raw_response_is_zero=zero(raw),
                old_signed_raw_response=sparse_col(raw),
                old_actual_gauge_pivot_columns=gp,old_actual_gauge_coefficients=sparse_col(gc),
                new_spinor_response=sparse_col(y),native_Dirac_on_witness_zero=True)


def main():
    D=Data(); gb,gf,g2=D.gauge_coefficients()
    _,a,G=bind(D)
    k=[s.Integer(j) for j in (1,1,0,0,0,0,0,0,0,0,0)]
    F=Fiber(D,k,gb,gf,g2)
    B=bosonic_wave_basis(D,F)
    W=fermionic_wave_basis(F)
    C=Lift(W)
    Kold=[simp(linear(f,k)*B) for f in D.fb]
    q=join(Kold)
    Hg=join([C.coordinates(F.redF*x) for x in Kold])
    av=[linear(f,k) for f in a]
    Am=join([simp(x*B) for x in av])
    assert zero(F.kf*q) and all(zero(x*linear(gb,k)) for x in av)
    gamma=G[0]+G[1]
    DN=s.SparseMatrix.diag(*([gamma]*8))
    assert zero(gamma**2) and rank(DN)==16
    old_factors,N=evaluate(Hg,Am)
    raw_factors,_=evaluate(q,Am)
    form_cols=[i for i in range(B.cols) if zero(B[:D.H.cols,i])]
    assert len(form_cols)==22
    js=[j*B.cols+i for j in range(8) for i in form_cols]
    form_factors,_=evaluate(Hg[:,js],Am[:,js])
    form_raw_factors,Nfr=evaluate(q[:,js],Am[:,js])
    native=dict(Dirac_rank=rank(DN),kernel_dimension=32-rank(DN),
                Dirac_residual_rank_on_charge_images=rank(DN*Am),
                Dirac_residual_rank_on_old_relations=rank(DN*Am*N))
    assert zero(DN*Am)
    assert (old_factors['old_generated_rank'],old_factors['new_generated_rank'],
            old_factors['augmented_rank'],form_factors['augmented_rank'])==(32,16,48,44)
    assert old_factors['rank_on_old_relations']==native['kernel_dimension']==16
    w=relation(Hg,q,Am,DN,N,B,D,gf,F,k)
    wf=relation(Hg[:,js],q[:,js],Am[:,js],DN,Nfr,B[:,form_cols],D,gf,F,k)
    assert wf['old_signed_raw_response_is_zero']
    rec=ROOT/'docs/11d-offshell-work/P05/p05_doublet_dilatino_vector_candidate-20261202.json'
    sha=sha256(rec.read_bytes()).hexdigest()
    assert sha=='f6b92aca1caef45a2107ac95e94f35b7ae8f117c00213af14bdb3d1e6747dccd'
    print(json.dumps(dict(schema='p05-six-dilatino-native-null-readout-v1',source_receipt_sha256=sha,
         momentum=list(map(int,k)),old_physical_BF=[B.cols,W.cols],pure_form_input_count=len(form_cols),
         old_fermion_gauge_rank=rank(linear(gf,k)),old_boson_gauge_rank=rank(linear(gb,k)),
         gauged_wave_test=old_factors,raw_fermion_comparison=raw_factors,pure_form_wave_test=form_factors,
         pure_form_raw_fermion_comparison=form_raw_factors,
         native_Dirac=native,old_relations_fill_native_Dirac_kernel=True,
         literal_relation=w,literal_pure_form_zero_raw_relation=wf,
         rotated_holdout='not reached: reference inclusion failed',
         scope='frozen source variation, actual old waves modulo gauge at zero tilt; no appended action or completion'),indent=2))


if __name__=='__main__':main()
