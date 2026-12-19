"""Test the pair loophole with the internal symmetry kept or reduced; no transformation ansatz."""
from itertools import combinations_with_replacement, product
from collections import Counter
import json
import p05_hidden_charge_gate as su3
from p05_six_gravitino_aux_floor import one,v,spin,twoform,mult,tensor,dim,label

def main():
    # Physical Spin(3) spin 3/2 can only come from ext spatial vector (spin 1)
    # times the spin doublet; gamma-trace subtraction has only spin 1/2.
    internal_spin_half=su3.one+su3.seven
    spin32_mult=su3.irreps(internal_spin_half)
    assert spin32_mult=={(0,0):2,(1,0):1,(0,1):1}
    f=su3.irreps(su3.tensor(su3.space,4*internal_spin_half))
    assert f=={(0,0):40,(0,1):28,(1,0):28,(1,1):8,(2,0):4,(0,2):4}
    even=mult(4,one)+v;odd=mult(2,spin)
    ordinary_f=mult(2,tensor(v,spin)+spin);assert dim(ordinary_f)==40
    # No auxiliary fermions at the absolute 40|40 floor, hence F must match exactly.
    options=sorted((p,a,b) for p in range(2) for a in range(1,6) for b in range(1,6) if a*b<=5)
    fits=[]
    for n in range(1,6):
        for L in combinations_with_replacement(options,n):
            if sum(a*b for p,a,b in L)!=5:continue
            em=Counter((a,b) for p,a,b in L if p==0);fm=Counter((a,b) for p,a,b in L if p==1)
            if tensor(em,odd)+tensor(fm,even)==ordinary_f:
                fits.append((L,tensor(em,even)+tensor(fm,odd)))
    assert len(fits)==1
    M,B=fits[0];assert M==((0,1,1),(0,2,2))
    st=Counter({(3,3):1})+v+one # traceless symmetric 5D tensor
    spin5_vector=v+one
    # C2 labels (a,b); the central sign is (-1)^a. Max auxiliary deficit is 24.
    small={(a,b):(a+1)*(b+1)*(a+b+2)*(a+2*b+3)//6
           for a in range(0,25,2) for b in range(25)}
    small={k:d for k,d in small.items() if d<=24}
    assert small=={(0,0):1,(0,1):5,(2,0):10,(0,2):14}
    types=(one,spin5_vector,twoform+v,st)
    cases=[]
    for r in range(5):
        raw=mult(4-r,v)+mult(r,twoform)
        contains=not(raw-B)
        if r<=1:assert contains
        else:assert not contains
        if r==1:assert B-raw==st+spin5_vector+mult(3,one)
        lifts=[]
        if contains:
            deficit=B-raw
            for c in product(*(range(dim(deficit)//dim(T)+1) for T in types)):
                if sum((mult(n,T) for n,T in zip(c,types)),Counter())==deficit:lifts.append(c)
        assert lifts==([(3,1,0,1)] if r==1 else [])
        cases.append(dict(number_of_two_forms=r,ordinary_boson_dimension=dim(raw),
                          contained_at_40=contains,ungauged_aux_lifts_scalar_vector_twoform_sym0=lifts,deficit=label(B-raw) if contains else None))
    print(json.dumps(dict(schema='p05-paired-gravitino-preflight-v1',
        temporal_ordinary_fermion_multiplicities=label(f),
        external_spin_3half_multiplicities_at_null=label(spin32_mult),
        unique_40_oscillator_multiplicity=M,paired_character_cases=cases,
        scope='ordinary fields plus regular homogeneous auxiliaries; the paired 40 test forgets internal SU3'),indent=2))
if __name__=='__main__':main()
