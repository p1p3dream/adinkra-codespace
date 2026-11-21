"""Conditional full three-form FB comparison to the pinned first-order source."""
import hashlib,itertools,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
manifest=json.loads((root/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())
for family in ('QGAUGEP1','H1760MJ1'):
    info=manifest['formats'][family]; path=root/info['path']
    before=path.stat()
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    after=path.stat()
    assert (before.st_size,before.st_mtime_ns,before.st_ino)==(after.st_size,after.st_mtime_ns,after.st_ino)
    assert after.st_size==info['expected_bytes'] and h.hexdigest()==info['sha256']
base=(root/manifest['formats']['H1760MJ1']['path']).read_bytes()
off=8+2*1024*8
g=np.frombuffer(base,dtype=np.int8,count=11*1024,offset=off).reshape(11,32,32)
gi=g.astype(np.int64); ident=np.eye(32,dtype=np.int64)
for aa in range(11):
    for bb in range(11):
        expected=2*(-1 if aa==0 else 1)*ident if aa==bb else np.zeros((32,32),dtype=np.int64)
        assert np.array_equal(gi[aa]@gi[bb]+gi[bb]@gi[aa],expected)
steps=[]
for axis in range(11):
    s=[]
    for spin in range(32):
        hit=np.flatnonzero(g[axis,:,spin]);assert len(hit)==1
        s.append((int(hit[0]),int(g[axis,hit[0],spin])))
    steps.append(s)
def word(axes,spin):
    sign=1
    for axis in reversed(axes):
        spin,z=steps[axis][spin];sign*=z
    return spin,sign
q=manifest['formats']['QGAUGEP1']; FB=np.memmap(root/q['path'],dtype='<i4',mode='r',offset=q['arrays'][1]['offset'],shape=(11,32,352,231))
tri=list(itertools.combinations(range(11),3))
assert len(tri)==165
nonzero=0;zero_slices=0;checked=0;patterns={'five_gamma':0,'three_gamma':0,'vanishing_field_strength':0}
for triidx,(a,b,c) in enumerate(tri):
    col=66+triidx
    for p in range(11):
        if p in (a,b,c):
            view=FB[p,:,:,col]
            assert np.count_nonzero(view)==0,(p,(a,b,c))
            checked+=view.size;zero_slices+=1;patterns['vanishing_field_strength']+=view.size
            continue
        quad=(p,a,b,c)
        for v in range(11):
            if v in quad:
                pos=quad.index(v);axes=quad[:pos]+quad[pos+1:]
                source_factor=2*((-1)**pos)
                kind='three_gamma'
            else:
                axes=(v,p,a,b,c)
                source_factor=-( -1 if v==0 else 1)
                kind='five_gamma'
            for alpha in range(32):
                out,sign=word(axes,alpha)
                vec=FB[p,alpha,v*32:(v+1)*32,col]
                assert int(vec[out])==-source_factor*sign,(p,alpha,v,col,out,int(vec[out]),-source_factor*sign)
                assert np.count_nonzero(vec)==1,(p,alpha,v,col)
                checked+=32;nonzero+=1;patterns[kind]+=1
assert checked==11*32*352*165
# A sign flip in the five-gamma source coefficient must fail on a forced
# nonzero structural cell. The actual full comparison above uses its printed sign.
p0,a0,b0,c0,v0,alpha0=0,1,2,3,4,0
t0,sgn0=word((v0,p0,a0,b0,c0),alpha0)
assert int(FB[p0,alpha0,v0*32+t0,66+tri.index((a0,b0,c0))])==(-1 if v0==0 else 1)*sgn0
assert int(FB[p0,alpha0,v0*32+t0,66+tri.index((a0,b0,c0))])!=-(-1 if v0==0 else 1)*sgn0
print(json.dumps({'schema':'offshell11-source-threeform-fb-v1','source':'arXiv:0901.4860 Eq. (237), p. 39; structural coefficient after factoring i*ktilde, before opposite-signature conversion','identity':'direct physical source A-to-psi coefficient divided by i*ktilde equals -2 times stored six_FB/6 before signature, field and Fourier rescaling','coefficients_checked':checked,'nonzero_coefficients':nonzero,'zero_field_strength_slices':zero_slices,'pattern_counts':patterns,'QGAUGEP1_sha256':q['sha256'],'H1760MJ1_sha256':manifest['formats']['H1760MJ1']['sha256'],'five_gamma_sign_mutation_detected':True,'source_signature':'(+,-,...,-)','stored_signature':'(-,+,...,+)','physical_adapter_complete':False},indent=2,sort_keys=True))
