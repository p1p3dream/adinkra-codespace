"""Conditional full BF and metric-FB comparison to pinned first-order laws."""
import hashlib,itertools,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
manifest=json.loads((root/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())
for family in ('QGAUGEP1','H1760MJ1'):
    info=manifest['formats'][family];path=root/info['path'];before=path.stat();h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    after=path.stat()
    assert (before.st_size,before.st_mtime_ns,before.st_ino)==(after.st_size,after.st_mtime_ns,after.st_ino)
    assert after.st_size==info['expected_bytes'] and h.hexdigest()==info['sha256']
base=(root/manifest['formats']['H1760MJ1']['path']).read_bytes();off=8+2*1024*8
g=np.frombuffer(base,dtype=np.int8,count=11*1024,offset=off).reshape(11,32,32)
c=np.frombuffer(base,dtype=np.int8,count=1024,offset=off+11*1024).reshape(32,32)
assert np.array_equal(c,-g[0])
steps=[]
for a in range(11):
    s=[]
    for spin in range(32):
        hit=np.flatnonzero(g[a,:,spin]);assert len(hit)==1;s.append((int(hit[0]),int(g[a,hit[0],spin])))
    steps.append(s)
c_steps=[]
for spin in range(32):
    hit=np.flatnonzero(c[:,spin]);assert len(hit)==1;c_steps.append((int(hit[0]),int(c[hit[0],spin])))
def word(axes,spin):
    sign=1
    for axis in reversed(axes):spin,z=steps[axis][spin];sign*=z
    return spin,sign
def lowered(axes,alpha,spin):
    t,sgn=word(axes,spin)
    if 0 in axes:sgn*=(-1)**axes.count(0)
    return sgn*int(c[alpha,t])
sym=list(itertools.combinations_with_replacement(range(11),2));sym_idx={x:i for i,x in enumerate(sym)}
tri=list(itertools.combinations(range(11),3))
q=manifest['formats']['QGAUGEP1'];path=root/q['path']
BF=np.memmap(path,dtype='<i4',mode='r',offset=q['arrays'][0]['offset'],shape=(32,231,352))
FB=np.memmap(path,dtype='<i4',mode='r',offset=q['arrays'][1]['offset'],shape=(11,32,352,231))
checks={'BF_metric':0,'BF_threeform':0,'six_FB_metric':0};nonzero={k:0 for k in checks}
for alpha in range(32):
    for row,(a,b) in enumerate(sym):
        expected=np.zeros(352,dtype=np.int32)
        for spin in range(32):
            expected[a*32+spin]+=lowered((b,),alpha,spin)
            expected[b*32+spin]+=lowered((a,),alpha,spin)
        view=BF[alpha,row,:]
        assert np.array_equal(view,expected),('BF metric',alpha,row)
        checks['BF_metric']+=view.size;nonzero['BF_metric']+=np.count_nonzero(expected)
    for tridx,(a,b,d) in enumerate(tri):
        expected=np.zeros(352,dtype=np.int32)
        for spin in range(32):
            expected[d*32+spin]-=lowered((a,b),alpha,spin)
            expected[b*32+spin]+=lowered((a,d),alpha,spin)
            expected[a*32+spin]-=lowered((b,d),alpha,spin)
        view=BF[alpha,66+tridx,:]
        assert np.array_equal(view,expected),('BF form',alpha,tridx)
        checks['BF_threeform']+=view.size;nonzero['BF_threeform']+=np.count_nonzero(expected)
for p in range(11):
    for alpha in range(32):
        for v in range(11):
            expected=np.zeros((32,66),dtype=np.int32)
            for j in range(11):
                if j==p:continue
                col=sym_idx[tuple(sorted((v,j)))]
                t,sign=word((p,j),alpha)
                expected[t,col]-=3*sign
            view=FB[p,alpha,v*32:(v+1)*32,:66]
            assert np.array_equal(view,expected),('FB metric',p,alpha,v)
            checks['six_FB_metric']+=view.size;nonzero['six_FB_metric']+=np.count_nonzero(expected)
assert checks=={'BF_metric':743424,'BF_threeform':1858560,'six_FB_metric':8177664},checks
metric_spin=next(s for s in range(32) if lowered((0,),0,s))
metric_cell=int(BF[0,sym_idx[(0,0)],metric_spin])
assert metric_cell==2*lowered((0,),0,metric_spin)
assert metric_cell!=lowered((0,),0,metric_spin)
form_spin=next(s for s in range(32) if lowered((0,1),0,s))
form_cell=int(BF[0,66+tri.index((0,1,2)),2*32+form_spin])
assert form_cell==-lowered((0,1),0,form_spin)
assert form_cell!=lowered((0,1),0,form_spin)
out,sign=word((0,2),0)
fb_cell=int(FB[0,0,1*32+out,sym_idx[(1,2)]])
assert fb_cell==-3*sign and fb_cell!=3*sign
print(json.dumps({'schema':'offshell11-source-bf-metric-fb-v1','source':'arXiv:0901.4860 Eqs. (236)-(238), pp. 39-40; formal same-gamma structural comparison before opposite-signature conversion','identities':['source metric BF = i/8 * stored BF metric','source three-form BF = ktilde * stored BF three-form','source metric FB = stored six_FB metric / 12 for unweighted derivative bracket'],'coefficients_checked':checks,'nonzero_coefficients':{k:int(v) for k,v in nonzero.items()},'charge_equals_negative_time_gamma':True,'mutation_controls':['metric_diagonal_halving','threeform_bf_sign_flip','metric_fb_sign_flip'],'QGAUGEP1_sha256':q['sha256'],'H1760MJ1_sha256':manifest['formats']['H1760MJ1']['sha256'],'source_signature':'(+,-,...,-)','stored_signature':'(-,+,...,+)','physical_adapter_complete':False},indent=2,sort_keys=True))
