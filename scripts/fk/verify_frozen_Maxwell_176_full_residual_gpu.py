#!/usr/bin/env python3
"""Prove the full rational Maxwell through-D25 residual by bounded large-prime replay."""
from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_int64, c_void_p
from fractions import Fraction as Q
from hashlib import file_digest
import json
from math import isqrt, lcm, prod, gcd
from pathlib import Path

import numpy as np

TAGS=('D29','E29','D27','E27','D25','E25','Metric26','Metric24')
TAGS_D23=('D29','E29','D27','E27','D25','E25','D23','E23','Metric26','Metric24','Metric22')
TAGS_COMPLETE=tuple(f'{s}{k}' for k in range(29,16,-2) for s in ('D','E'))+tuple(
    f'Metric{k}' for k in range(26,15,-2))
PROFILES=(TAGS,TAGS_D23,TAGS_COMPLETE)


def sha(path):
    with path.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def prime(p):
    return p>=5 and p%4==1 and all(p%d for d in range(3,isqrt(p)+1,2))


def imag(p):
    g=2
    while pow(g,(p-1)//2,p)!=p-1:
        g+=1
    i=pow(g,(p-1)//4,p)
    assert i*i%p==p-1
    return min(i,p-i)


def prepare(candidate,capacity,packet,weights,out,d23=False,complete=False):
    C=json.loads(candidate.read_text())
    assert C['hashes']['capacity']==sha(capacity)
    G=json.loads(capacity.read_text())
    assert G['input_sha256']==dict(packet=sha(packet/'packet.json'),weights=sha(weights))
    boundary={}
    if complete:
        P=json.loads((packet/'packet.json').read_text())
        assert C['exact_verified_pivot_rows']==P['source_count'] and C['normalization']==-2
        assert C['hashes']['packet']==sha(packet/'packet.json')
        assert C['source_columns']==P['joint_columns']
        tags=TAGS_COMPLETE
        assert sha(packet/'B-imag.i32')==P['hashes']['B-imag.i32']
        A=np.fromfile(packet/'B-imag.i32',dtype='<i4').reshape(32,32)
        assert np.array_equal(A,A.T) and not A.diagonal().any()
        assert np.count_nonzero(A)==16 and np.count_nonzero(np.any(A,axis=1))==16
        pairs=A[np.triu(A!=0)]
        assert len(pairs)==8 and all(abs(int(x))==4096 for x in pairs)
        # With the pinned orientation the first exact field fixes the sign.
        # The signed relation itself is checked independently at every lift prime.
        multiplier=prod(map(lambda x:abs(int(x)),pairs))
        assert multiplier%257==1
        boundary=dict(bottom_index=P['bottom_index'],bottom_to_top_multiplier=str(multiplier))
    elif d23:
        P=json.loads((packet/'packet.json').read_text())
        assert C['exact_verified_pivot_rows']==124 and C['normalization']==-2
        assert C['hashes']['packet']==sha(packet/'packet.json')
        assert C['source_columns']==P['joint_columns']
        tags=TAGS_D23
    else:
        assert C['verified_characteristic_zero_subsystem_rows']==88
        tags=TAGS
    y=[(int(j),Q(a),Q(b)) for j,a,b in C['candidate']]
    assert len(y)==len(set(j for j,_,_ in y)) and y==sorted(y)
    D=lcm(*(x.denominator for _,a,b in y for x in (a,b)))
    co=[(j,int(D*a),int(D*b)) for j,a,b in y]
    content=gcd(D,*(x for _,a,b in co for x in (a,b)))
    D//=content
    co=[(j,a//content,b//content) for j,a,b in co]
    L=sum(abs(a)+abs(b) for _,a,b in co)
    bounds={k:int(G['absolute_numerator_bound'][k])*L for k in tags}
    bounds['A3_top']=int(G['absolute_numerator_bound']['A3'])*L+2*D*G['denominator']['A3']
    if complete:
        bounds['A3_bottom']=int(G['absolute_numerator_bound']['A3'])*L+2*D*multiplier*G['denominator']['A3']
    product=1
    primes=[]
    for p in range((1<<21)-3,1<<20,-4):
        if prime(p) and all(t%p for t in G['denominator'].values()):
            primes.append(p)
            product*=p
            if product>2*max(bounds.values()):break
    assert product>2*max(bounds.values())
    source=dict(schema=('11d-Maxwell-all-bands-rational-residual-plan-v1' if complete else
                        '11d-Maxwell-quartic-full-rational-residual-plan-v1' if d23 else
                        '11d-Maxwell-176-full-rational-residual-plan-v1'),
         inputs=dict(candidate=sha(candidate),capacity=sha(capacity),**G['input_sha256']),
         tags=list(tags),
         row_bounds={k:str(v) for k,v in bounds.items()},primes=primes,prime_product=str(product),
         common_source_denominator=str(D),integral_coefficient_l1=str(L),
         coefficients=[[j,str(a),str(b)] for j,a,b in co],**boundary)
    out.write_text(json.dumps(source,indent=2,sort_keys=True)+'\n')
    print('prime pairs',len(primes),'product bits',product.bit_length(),'residual bound bits',max(bounds.values()).bit_length(),flush=True)


class Routes:
    def __init__(self,root,S,source_count,library,integral=False):
        import torch
        self.lib=CDLL(str(library.resolve()))
        f=self.lib.fk_maxwell_one_route_grid
        f.argtypes=[c_void_p,c_int64,*([c_void_p]*6),c_int64,c_int,c_void_p,c_void_p]
        f.restype=c_int
        if integral:
            q=self.lib.fk_maxwell_gaussian_route_grid
            q.argtypes=[c_void_p,c_void_p,c_int64,*([c_void_p]*6),
                        c_int64,c_int64,c_int64,c_int,c_void_p,c_void_p]
            q.restype=c_int
        offset=np.fromfile(root/'A3-route-offsets.u64',dtype='<u8')
        route=np.memmap(root/'A3-routes.bin',dtype='<i4',mode='r').reshape(-1,3)
        assert offset[0]==0 and int(offset[-1])==len(route) and np.all(offset[1:]>=offset[:-1])
        maxl=int(np.diff(offset).max(initial=0))
        assert maxl*(2**21)<2**63
        formt=S['A3_by_word']
        pairs=np.argwhere(S['A3_by_word_valid'])
        word=np.zeros(len(S['A3_rows']),dtype=np.int32)
        form=np.zeros_like(word)
        entries=formt[pairs[:,0],pairs[:,1]]
        assert np.array_equal(np.sort(entries[:,1]),np.arange(len(word)))
        expected=320*(4960+32)+496+1
        assert int(route[:,0].min())>=0 and int(route[:,0].max())<expected
        assert int(route[:,1].min())>=0 and int(route[:,1].max())<source_count
        assert int(route[:,2].min())>=-4 and int(route[:,2].max())<=4
        word[entries[:,1]]=pairs[:,0]
        form[entries[:,1]]=entries[:,0]
        assert int(form.min())>=0 and int(form.max())<165
        self.offset=torch.from_numpy(offset.astype(np.int64)).cuda()
        self.route=torch.from_numpy(np.array(route)).cuda()
        self.word=torch.from_numpy(word).cuda()
        self.form=torch.from_numpy(form).cuda()
        self.count=len(word)
        self.stride=expected

    def apply(self,D,b,x):
        import torch
        from run_frozen_Maxwell_weighted_gpu import phase_table
        f=self.lib.fk_maxwell_one_route_grid
        assert b.is_contiguous() and x.is_contiguous() and b.dtype==torch.float64 and x.dtype==torch.int64
        assert b.shape==(165,self.stride) and x.shape[1]==1
        out=torch.empty((self.count,1),device='cuda',dtype=torch.int64)
        ph=phase_table(D)
        assert f(b.data_ptr(),self.stride,x.data_ptr(),self.route.data_ptr(),self.offset.data_ptr(),
                 self.word.data_ptr(),self.form.data_ptr(),ph.data_ptr(),D.p,self.count,out.data_ptr(),
                 torch.cuda.current_stream().cuda_stream)==0
        return out

    def gaussian(self,D,b,x,den):
        import torch
        from run_frozen_Maxwell_weighted_gpu import phase_table
        f=self.lib.fk_maxwell_gaussian_route_grid
        assert all(v.is_contiguous() and v.dtype==torch.int64 and v.shape==(165,self.stride) for v in b)
        assert x.is_contiguous() and x.dtype==torch.int64 and x.shape[1]==1
        out=torch.empty((self.count,1),device='cuda',dtype=torch.int64)
        ph=phase_table(D)
        assert f(b[0].data_ptr(),b[1].data_ptr(),self.stride,x.data_ptr(),self.route.data_ptr(),
                 self.offset.data_ptr(),self.word.data_ptr(),self.form.data_ptr(),ph.data_ptr(),
                 D.p,D.i,pow(den,-1,D.p),self.count,out.data_ptr(),torch.cuda.current_stream().cuda_stream)==0
        return out


def combined_source(device,raw,coeff):
    import torch
    p,i=device.p,device.i
    out=[]
    entries=raw if isinstance(raw,list) else [(raw,coeff)]
    for x_raw,c in entries:
        if not c:
            out.append(torch.zeros((len(x_raw),1),dtype=torch.int64,device='cuda'))
            continue
        if x_raw.ndim==2:
            x=x_raw%p
        else:
            x=torch.zeros(x_raw.shape[:-1],dtype=torch.int64,device='cuda')
            q=pow(2,32,p)
            signed=x_raw.dtype==torch.int32
            for j in range(x_raw.shape[-1]-1,-1,-1):
                u=(x_raw[...,j].to(torch.int64)&0xffffffff) if signed else x_raw[...,j]
                x=(x*q+u)%p
            negative=(x_raw[...,-1]<0) if signed else (x_raw[...,-1]>>31)
            x=(x-negative.to(torch.int64)*pow(2,32*x_raw.shape[-1],p))%p
        y=device.data(np.asarray([(a%p+i*(b%p))%p for _,a,b in c],dtype=np.int64)).reshape(-1,1)
        out.append(device.center(device.dot(device.center(x),device.center(y),len(c)*device.m**2)).to(torch.int64))
    return torch.cat(out)


def field(prior,bank,packet,G,S,C,raw,metric,R,coeff,device,integral_bank=None,tags=TAGS):
    p,i=device.p,device.i
    device.mark('initial')
    z=combined_source(device,raw,coeff)
    device.mark('candidate_source')
    if integral_bank is None:
        B,_=device.matrix(prior,S,bank)
        v=device.g(G['V3I'],int(G['V3I_div']))
        for j in range(0,B.shape[1],8192):
            w=B[:,j:j+8192].contiguous()
            B[:,j:j+8192]=device.center(device.dot(v,w,165*device.m**2))
        A=R.apply(device,B,z)
        del B
    else:
        B,M=integral_bank
        A=R.gaussian(device,B,z,M['denominator'])
    device.mark('literal_A3_routes')
    Q0=C['Q']; u=C['Qcolumns']
    base=np.zeros((10560,5280),dtype=np.int32)
    a,b=Q0['real'].astype(np.int64),Q0['imag'].astype(np.int64)
    base[Q0['rows'],u]=((a+i*b+device.m)%p-device.m).astype(np.int32)
    Xi=cartan_operator(device,device.data(base),4,G)
    P=cartan_operator(device,device.g(C['Rarita']),1,G)
    device.mark('weighted_descendant_banks')
    F={k:gpu_d(device,Xi if k[0]=='D' else P,A,C['packet'],k,
        'DA_inputs' if k.endswith('29') else 'DA'+k[1:]+'_inputs') for k in tags if k[0] in 'DE'}
    metric_names=[k for k in tags if k.startswith('Metric')]
    F.update(zip(metric_names,gpu_metric(device,z,packet,metric,all_sectors=True),strict=True))
    return A,F


def run(a):
    global torch, Device, all_arrays, cartan_operator, gpu_d, gpu_metric, phase_table
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays, cartan_operator, gpu_d, gpu_metric, phase_table
    C=json.loads(a.plan.read_text())
    tags=tuple(C.get('tags',TAGS))
    assert tags in PROFILES
    assert C['inputs']['packet']==sha(a.packet/'packet.json')
    assert C['inputs']['weights']==sha(a.weights)
    assert sha(a.packet/'weighted-packet.npz')==json.loads((a.packet/'packet.json').read_text())['hashes']['weighted-packet.npz']
    coeff=[(int(j),int(x),int(y)) for j,x,y in C['coefficients']]
    out=a.output
    out.mkdir(parents=True,exist_ok=True)
    pending=[(257,16)] if a.canary is not None else [(p,i) for p in C['primes'] for i in (imag(p),p-imag(p))]
    pending=[(p,i) for p,i in pending if not (out/f'{p}-{i}.json').exists()]
    if not pending:return
    G=all_arrays(a.weights); S=all_arrays(a.prior/'stage.npz')
    P=all_arrays(a.packet/'weighted-packet.npz')
    mask=[j for j,_,_ in coeff]
    if a.source_partitions is not None:
        partitions=json.loads(a.source_partitions.read_text())
        assert partitions['packet_sha256']==C['inputs']['packet']
        matrix_raw=P['signed_limbs']
        assert matrix_raw.dtype==np.uint32 and list(matrix_raw.shape[:2])==partitions['source_shape']
        raw=[]
        r0,c0=0,0
        for nr,nc in partitions['ordered_part_shapes']:
            r1,c1=r0+nr,c0+nc
            slab=matrix_raw[r0:r1]
            assert not np.any(slab[:,:c0]) and not np.any(slab[:,c1:])
            sub=[u for u in coeff if c0<=u[0]<c1]
            raw.append((torch.from_numpy(np.ascontiguousarray(slab[:,[j for j,_,_ in sub],:]).view(np.int32)).cuda(),sub))
            r0,c0=r1,c1
        assert (r0,c0)==matrix_raw.shape[:2]
        del P['signed_limbs'],matrix_raw,slab
        source_count=r0
    elif 'signed_limbs' in P:
        raw=torch.from_numpy(P['signed_limbs'][:,mask,:].astype(np.int64)).cuda()
        source_count=len(raw)
        del P['signed_limbs']
    else:
        raw=torch.from_numpy(P['values'][:,mask].astype(np.int64)).cuda()
        source_count=len(raw)
        del P['values']
    # Route dimensions were bound by the authenticated packet source file.
    R=Routes(a.packet,P,source_count,a.library,a.integral_bank)
    Q0=all_arrays(a.prior/'raw-DA3-primitive-curl.npz')
    C0=dict(packet=P,Q=Q0,Qcolumns=np.repeat(np.arange(5280),np.diff(Q0['offsets'].astype(np.int64))),
            Rarita=np.load(a.prior/'Euler-banks.npz')['Rarita'])
    metric=all_arrays(a.packet/'metric-gauge.npz')
    D=int(C['common_source_denominator'])
    inputs={'plan':sha(a.plan),'route':sha(a.packet/'A3-routes.bin'),
            'route_offsets':sha(a.packet/'A3-route-offsets.u64'),'route_kernel':sha(a.library)}
    if a.source_partitions is not None:
        inputs['source_partitions']=sha(a.source_partitions)
    exact=None
    if a.integral_bank:
        from build_frozen_Maxwell_gaussian_bank_gpu import build
        exact=build(S,G,a.bank)
        info=out/'gaussian-bank.json'
        bound=exact[1].copy()
        bound.pop('elapsed_seconds')
        info.write_text(json.dumps(bound,indent=2,sort_keys=True)+'\n')
        inputs['exact_gaussian_bank']=sha(info)
    for p,i in pending:
        dev=Device(p,i,wide=True)
        A,Z=field(a.prior,a.bank,a.packet,G,S,C0,raw,metric,R,coeff,dev,exact,tags)
        observed=int(A[0].item())%p
        checks={k:int(torch.count_nonzero(x).item()) for k,x in Z.items()}
        n={k:len(x) for k,x in Z.items()}
        assert observed==(-2*D)%p and not any(checks.values()),(p,i,observed,checks)
        bottom={}
        if 'bottom_index' in C:
            v=int(A[C['bottom_index']].item())%p
            expected=((-2*D)*int(C['bottom_to_top_multiplier']))%p
            assert v==expected,(p,i,'physical bottom disagrees with top',v,expected)
            bottom['bottom_normalization']=v
        if a.canary is not None:
            old=np.load(a.canary)
            z=np.zeros(176,dtype=np.int64)
            z[mask]=[(u+i*v)%p for _,u,v in coeff]
            assert np.array_equal((old['A3'].astype(np.int64)@z)%p,A.cpu().numpy()[:,0]%p)
            assert all(np.array_equal((old[k].astype(np.int64)@z)%p,U.cpu().numpy()[:,0]%p) for k,U in Z.items())
        dev.mark('field_complete')
        report=dict(schema='11d-Maxwell-176-full-residual-field-v1',
            prime=p,imag=i,inputs=inputs,normalization=observed,zero_counts=checks,
            exact_rows=n,certified_dot_bound=dev.max_dot_bound,
            elapsed_seconds=dev.events['field_complete']-dev.events['initial'],
            canary_full_rows_equal=(a.canary is not None),**bottom)
        target=out/f'{p}-{i}.json'
        tmp=target.with_suffix('.tmp')
        tmp.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
        tmp.replace(target)
        print(p,i,'full residual zero',sum(n.values()),report['elapsed_seconds'],flush=True)


def seal(plan,out,receipt,rank_plan=None,capacity=None):
    C=json.loads(plan.read_text())
    tags=tuple(C.get('tags',TAGS))
    assert tags in PROFILES
    roots=C['primes']
    assert len(set(roots))==len(roots) and all(prime(p) for p in roots)
    M=prod(roots)
    assert M==int(C['prime_product']) and M>2*max(map(int,C['row_bounds'].values()))
    rows=None
    hashes={}
    authority=None
    for p in roots:
        i=imag(p)
        for j in (i,p-i):
            f=out/f'{p}-{j}.json'
            F=json.loads(f.read_text())
            assert F['prime']==p and F['imag']==j and F['inputs']['plan']==sha(plan)
            assert F['certified_dot_bound']+p//2<2**53
            assert F['normalization']==(-2*int(C['common_source_denominator']))%p
            if tags==TAGS_COMPLETE:
                assert F['bottom_normalization']==(
                    -2*int(C['common_source_denominator'])*int(C['bottom_to_top_multiplier']))%p
            assert set(F['zero_counts'])==set(tags) and not any(F['zero_counts'].values())
            if rows is None:rows=F['exact_rows'];authority=F['inputs']
            assert rows==F['exact_rows'] and authority==F['inputs']
            hashes[f'{p}-{j}']=sha(f)
    assert rows and set(rows)==set(tags)
    if rank_plan is not None:
        d=json.loads(rank_plan.read_text())
        assert rows=={k:d['raw_row_counts'][k]['available_rows'] for k in tags}
    if 'exact_gaussian_bank' in authority:
        f=out/'gaussian-bank.json'
        assert sha(f)==authority['exact_gaussian_bank']
        b=json.loads(f.read_text())
        for k,v in b['exact_accumulation_bounds'].items():
            assert 0<v<2**(63 if k=='Cartan form int64' else 53)
        if capacity is not None:
            z=json.loads(capacity.read_text())
            assert C['inputs']['capacity']==sha(capacity)
            assert b['denominator']==z['denominator']['A3']
    r=dict(schema=('11d-Maxwell-full-exact-rational-all-bands-v1' if tags==TAGS_COMPLETE else
                   '11d-Maxwell-quartic-full-exact-rational-through-D23-v1' if tags==TAGS_D23 else
                   '11d-Maxwell-176-full-exact-rational-through-D25-v1'),
         characteristic_zero_verified=True,exact_constraint_rows=rows,
         exact_normalization_value=-2,prime_product_bits=M.bit_length(),
         bounding_bits=max(int(x).bit_length() for x in C['row_bounds'].values()),
         replay_input_hashes=authority,residue_receipts=hashes,
         scope=('Complete stated frozen Maxwell matter packet on the exact mass shell, including bottom volume. Off-shell gauge quotient is not tested.' if tags==TAGS_COMPLETE else
                'Degree-23 matter and degree-22 metric cutoffs in the quartic-enlarged Maxwell packet; lower bands and off-shell quotient not tested.' if tags==TAGS_D23 else
                'Degree-25 matter and degree-24 metric cutoffs in the cubic Maxwell packet; lower bands and off-shell quotient not tested.'))
    if tags==TAGS_COMPLETE:
        r['exact_bottom_normalization']=str(-2*int(C['bottom_to_top_multiplier']))
    receipt.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print('characteristic-zero full residual certified',sum(rows.values()),'lower-band rows plus previously certified upper subsystem',flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    z=p.add_subparsers(dest='action',required=True)
    a=z.add_parser('prepare')
    for k in ('candidate','capacity','packet','weights','out'):a.add_argument(k,type=Path)
    profile=a.add_mutually_exclusive_group()
    profile.add_argument('--d23',action='store_true')
    profile.add_argument('--complete',action='store_true')
    a=z.add_parser('run')
    for k in ('prior','bank','packet','weights','plan','library','output'):a.add_argument(k,type=Path)
    a.add_argument('--canary',type=Path)
    a.add_argument('--integral-bank',action='store_true')
    a.add_argument('--source-partitions',type=Path)
    a=z.add_parser('seal')
    for k in ('plan','out','receipt'):a.add_argument(k,type=Path)
    a.add_argument('--rank-plan',type=Path)
    a.add_argument('--capacity',type=Path)
    a=p.parse_args()
    if a.action=='prepare':prepare(a.candidate,a.capacity,a.packet,a.weights,a.out,a.d23,a.complete)
    elif a.action=='run':run(a)
    else:seal(a.plan,a.out,a.receipt,a.rank_plan,a.capacity)


if __name__=='__main__':
    main()
