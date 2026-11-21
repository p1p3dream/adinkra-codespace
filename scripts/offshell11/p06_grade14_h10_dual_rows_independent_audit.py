#!/usr/bin/env python3
"""Independent selected h10 dual target rows and conditional source-rank audit."""
from __future__ import annotations
import hashlib,itertools,json,struct,subprocess,tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_independent_audit import right_charge,word_action
ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'docs/11d-offshell-work/P06'
JETS=P/'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
TARGET=P/'actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json'
RANK=P/'actual-image-curvature-fourform-grade14-h10-conditional-target-rank2.json'
SOURCE=P/'actual-image-curvature-fourform-grade14-h10-source-regression.json'
H8=P/'actual-image-curvature-fourform-grade14-h8-three-row-necessary-reduction.json'
PRE=P/'actual-image-curvature-fourform-grade14-h10-conditional-preflight.json'
FORWARD=P/'actual-image-curvature-fourform-grade14-h10-small-forward-dual-crosscheck.json'
CPP=ROOT/'scripts/offshell11/p06_grade14_h10_dual_rows_independent.cpp'
OUT=P/'actual-image-curvature-fourform-grade14-h10-dual-conditional-independent-audit.json'
ROWS=((2452,1641),(27031,5739),(54817,26898),(5737,5739))
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,magic,values):
    path.write_bytes(magic+struct.pack('<I',len(values))+b''.join(struct.pack('<Iq',m,c) for m,c in sorted(values.items())))
def allowed(source,target,degree):
    difference=source^target;changed=difference.bit_count()
    if changed>degree or (degree-changed)&1:return
    fixed=0;equal=[]
    for mode in range(16):
        bit=1<<mode
        if difference&bit:fixed|=1<<(mode if source&bit else 31-mode)
        else:equal.append(mode)
    for chosen in itertools.combinations(equal,(degree-changed)//2):
        mask=fixed
        for mode in chosen:mask|=(1<<mode)|(1<<(31-mode))
        yield mask
def main():
    jet=json.loads(JETS.read_text());target=json.loads(TARGET.read_text());rank=json.loads(RANK.read_text())
    regression=json.loads(SOURCE.read_text());forward=json.loads(FORWARD.read_text());pre=json.loads(PRE.read_text());h8=json.loads(H8.read_text())
    assert all(x['passed'] for x in (jet,target,rank,regression,forward,pre,h8))
    entries=jet['entries'];assert len(entries)==6
    paths={x['name']:ROOT/x['payload'] for x in entries}
    for x in entries:assert sha(paths[x['name']])==x['payload_sha256']
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    wanted={output for _,output in ROWS};reverse={v:[] for v in wanted}
    for i,state in enumerate(states):
        for j in range(sizes[i]):
            pos=starts[i]+j;out=states[pos]
            if out not in reverse:continue
            raw=matrix[offsets[i]+j];assert raw%256==0
            coeff=raw//256+(660 if i==pos else 0)
            if coeff:reverse[out].append((state,coeff))
    for x in reverse.values():x.sort();assert len(x)==2
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    options=[]
    for j in range(32):
        v=[(i,int(transpose[i,j])) for i in range(32) if transpose[i,j]]
        assert len(v)==2 and v[0][0]<16<=v[1][0]
        options.extend((*v[0],*v[1]))
    groups=defaultdict(list)
    for x in entries:groups[(x['formal_degree'],x['radical_degree'])].append(x['name'])
    assert sorted(groups)==[(2,2),(6,4),(10,6),(14,8)]
    outputs=[]
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=tmp/'dual';subprocess.run(['c++','-O3','-std=c++17',str(CPP),'-o',str(exe)],check=True)
        opt=tmp/'options.bin';opt.write_bytes(struct.pack('<128i',*options))
        for inp,out in ROWS:
            values={};group_support={}
            for (degree,radial),names in groups.items():
                functional=defaultdict(int)
                for source,r in right_charge(inp).items():
                    for intermediate,left in reverse[out]:
                        for mask in allowed(source,intermediate,degree):
                            factor,produced=word_action(mask,source)
                            if factor and produced==intermediate:functional[mask]+=r*left*factor
                functional={k:v for k,v in functional.items() if v}
                assert functional and all(m.bit_count()==degree for m in functional)
                group_support[str(degree)]=len(functional)
                fp=tmp/f'f_{inp}_{degree}.bin';write(fp,b'P06F14I1',functional)
                for a in range(0,len(names),2):
                    pair=names[a:a+2]
                    if len(pair)==1:pair*=2
                    result=subprocess.run([str(exe),str(fp),str(opt),str(degree),str(radial),
                                           str(paths[pair[0]]),str(paths[pair[1]])],check=True,capture_output=True,text=True)
                    vals=[int(v) for v in result.stdout.split()];assert len(vals)==2
                    values[names[a]]=vals[0]
                    if a+1<len(names):values[names[a+1]]=vals[1]
            saved=next(v for v in target['rows'] if (v['input'],v['output'])==(inp,out))
            assert values==saved['source_values'],(inp,out,values,saved['source_values'])
            assert [list(v) for v in reverse[out]]==saved['fhat_reverse_row']
            for forward_entry in forward['entries']:
                value=next(v['value'] for v in forward_entry['selected_rows'] if (v['input'],v['output'])==(inp,out))
                assert values[forward_entry['name']]==value
            outputs.append({'input':inp,'output':out,'source_values':values,'functional_support_by_degree':group_support})
            print(inp,out,values,flush=True)
    # Independent exact 2x2 determinants on saved conditional source coordinates.
    source_names=target['source_names']
    branches={}
    for branch in ('plus','minus'):
        coords=rank['branches'][branch]['rows']
        assert [(x['input'],x['output']) for x in coords]==list(ROWS)
        vectors=rank['branches'][branch]['rows']
        projection=pre['branches'][branch]['h10_six_source_coordinate_projection']
        residual=h8['branches'][branch]['residual_source_basis']
        assert pre['branches'][branch]['source_basis']==residual
        assert projection==[[source[i] for i in (1,9,10,3,5,7)] for source in residual]
        assert len(projection)==2 and all(len(v)==6 for v in projection)
        for saved,row in zip(vectors,outputs):
            source=[row['source_values'][name] for name in source_names]
            derived=[sum(projection[k][j]*source[j] for j in range(6)) for k in range(2)]
            assert derived==saved['conditional_two_source_values'],(branch,row['input'],derived,saved)
        a,b=vectors[:2]
        minor=a['conditional_two_source_values'][0]*b['conditional_two_source_values'][1]-a['conditional_two_source_values'][1]*b['conditional_two_source_values'][0]
        assert minor==rank['branches'][branch]['selected_first_two_row_determinant'] and minor
        branches[branch]={'conditional_two_source_minor':minor,'raw_rank':2}
    receipt={'schema':'p06-grade14-h10-dual-conditional-independent-audit-v1','passed':True,
             'rows':outputs,'branches':branches,
             'scope':'Independent right-Q, PBW reverse row, exterior transpose rotor and six-source selected h10 values, plus exact conditional rank2. This is raw target only. Complete h9 correction and h10 selector remain open.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,TARGET,RANK,SOURCE,PRE,H8,FORWARD,CPP,fock.PBW,fock.GAMMA,*paths.values())}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
