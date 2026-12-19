"""Fixed non-scalar Euler restrictions after setting five upper blocks to zero."""
import json
from hashlib import sha256
from functools import lru_cache
from pathlib import Path
from itertools import product
from sympy import SparseMatrix, sympify
from p05_six_silent_one_form_exact import dm

def main():
    path=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
    name='p05_doublet_carrier_spin4_complement_rank33'
    raw=(path/(name+'-20261202.json')).read_bytes()
    assert sha256(raw).hexdigest()=='5f930ed5c7da0954ac2325825362feeded84957e8bc05cf4d5cfd5dd9b131da6'
    r=json.loads(raw)
    blob=(path/(name+'_matrix-20261202.json')).read_bytes()
    assert sha256(blob).hexdigest()==r['witness_matrix_sha256']
    z=json.loads(blob)
    # Doubled highest weights as in the exported compact chart. Its tensor
    # seeds concatenate irreps in lexicographic order, exterior sector first.
    edges={(0,0):6,(0,2):1,(1,1):4,(2,0):1}
    form={(0,0):4,(0,2):2,(1,1):4,(2,0):2}
    fourth={(0,0):11,(0,2):3,(1,1):8,(2,0):3,(2,2):1}
    def parts(a,b):
        return product(*(range(abs(i-j),i+j+1,2) for i,j in zip(a,b)))
    expected={(a,b,t,k,i,j) for a,n in form.items() for b,m in form.items()
              if a!=(0,0) and b!=(0,0) for t in parts(a,b)
              for k in range(fourth.get(t,0)) for i in range(n) for j in range(m)}
    given={(tuple(a),tuple(b),tuple(t),k,i,j) for a,b,t,k,i,j in z['parameter_coordinates']}
    assert expected==given and len(expected)==r['enlarged_joint_projection_rank']==664
    val=lru_cache(None)(sympify)
    for target,n in [((0,0),48),((0,2),36),((1,1),68),((2,0),36)]:
        keep=[]; cursor=0
        for a,na in sorted(edges.items()):
            for b,nb in sorted(form.items()):
                if target not in parts(a,b):continue
                if b!=(0,0):keep.extend(range(cursor,cursor+na*nb))
                cursor+=na*nb
        tag=','.join(str(i+1) for i in target)
        G=SparseMatrix(n,n,{(a,b):val(v) for a,b,v in z['extended_correction_forms'][tag]})
        fixed=G.extract(keep,keep)
        floor=dm(fixed).rank()
        print(tag,len(keep),floor,flush=True)
        assert (len(keep),floor)=={'1,1':(20,20),'1,3':(30,14),
                                  '2,2':(48,38),'3,1':(30,14)}[tag]

if __name__=='__main__':main()
