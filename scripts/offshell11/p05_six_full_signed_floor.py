"""Necessary 5D rest-frame inventory for the full signed +1 sector, no SU(3) imposed."""
import json
from collections import Counter
from p05_six_gravitino_aux_floor import one,v,twoform,spin,mult,tensor,dim,label

def main():
    B0=mult(8,one)+mult(6,v)+mult(2,twoform)
    F0=mult(2,tensor(v,spin))+mult(12,spin)
    assert (dim(B0),dim(F0))==(44,80)
    E=mult(4,one)+v; O=mult(2,spin)
    # At size 80 the multiplicity dimension is 10, and F must fit exactly.
    pieces=[]
    for a in range(1,11):
        for b in range(1,1+10//a):
            S=Counter({(a,b):1})
            for parity,(eb,ef) in enumerate([(E,O),(O,E)]):
                B,F=tensor(S,eb),tensor(S,ef)
                if not (F-F0): pieces.append(((parity,a,b),B,F))
    fits=[]
    def visit(i,B,F,used):
        if i==len(pieces):
            if F==F0:fits.append((B,used))
            return
        key,b,f=pieces[i]
        for n in range(1+min((F0[k]-F[k])//x for k,x in f.items())):
            visit(i+1,B+mult(n,b),F+mult(n,f),used+[(key,n)] if n else used)
    visit(0,Counter(),Counter(),[])
    assert len(fits)==2
    fits.sort(key=lambda z:bool(B0-z[0]))
    B,used=fits[0]
    assert not B0-B and B0-fits[1][0]==twoform
    assert dict(used)=={(0,1,1):2,(1,2,1):2,(1,1,2):2}
    aux=mult(2,twoform+v)+mult(2,v+one)+mult(6,one)
    assert B-B0==aux and dim(aux)==36
    print(json.dumps(dict(schema='p05-full-signed-rest-floor-v1',
        ordinary_each=[dim(B0),dim(F0)], tested_size_each=80,
        exact_fermion_character_fits=[dict(multiplicities=u,boson_shortfall=label(B0-b)) for b,u in fits],
        passing_aux_spatial_character=label(aux),aux_5d_tensors={'two_form':2,'vector':2,'scalar':6},
        scope='additive unchanged gauges; no auxiliary fermions at this floor; external Spin(4) only'),indent=2))

if __name__=='__main__':main()
