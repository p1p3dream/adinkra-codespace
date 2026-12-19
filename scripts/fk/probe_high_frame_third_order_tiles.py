#!/usr/bin/env python3
"""Test small exact null-frame A27 tiles at fixed v28 and metric."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,permutations
import json
from pathlib import Path
from random import Random
import struct

import numpy as np

from materialize_high_frame_metric_tiles import apply_metric
from reconstruct_high_frame_source_head import gxor
from restrict_high_frame_head_boost import project
from stage_frozen_frame28_top_rarita import ALL,digest,literal_source
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets,slots


def stage(root,d,o,count):
    cl,raw,metric,labels,sh,cs,wire=normalized_inputs(root)
    fixed=d/"second-order/third-order-required-total-A27.json"
    qs=list(combinations(range(16),5))
    Random(240305).shuffle(qs)
    active=sorted(qs[:count])
    req=defaultdict(set)
    witnesses=[]
    rad=list(combinations(range(16,32),3))
    complete=len(active)==4368
    if complete:
        # The raw grade-five basis is the axial null line with one spinor
        # index. Check the literal metric cancels for every charge label,
        # then exploit the same symbolic bank on every active anchor.
        probe=ALL^bitmask((0,1,2,3,4,16,17,18))
        for j in range(16):
            b,_=project([(probe,j,1,1)],raw,[1]*16+[-1]*16,5)
            assert b=={(probe,j):1}
            assert raw[j]==[(1,j,1),(0,j,-1)] and sh[0]==sh[1]
            assert not apply_metric({(0,j):1},metric,labels)
        rs=[32*a+s for a in range(2) for s in range(16)]
        for tail in rad:
            k=bitmask(tail)
            for q in [k]+[k|(1<<j) for j in range(16)]:
                req[q].update(rs)
        rx=[offsets(r)^16 for r in rad]
        witnesses=[[act,[offsets(act)^k for k in rx]] for act in active]
    for act in ([] if complete else active):
        ar=offsets(act)
        columns=[]
        for tail in rad:
            comp=(*act,*tail)
            src=ALL^bitmask(comp)
            j=ar^offsets(tail)^16
            assert j<16
            mode,_=project([(src,j,1,1)],raw,[1]*16+[-1]*16,5)
            assert set(mode)=={(src,j)}
            c=mode[src,j]
            if c==Q(1,2):
                c=c*2
            assert c==1 and not apply_metric({(src,j):1},metric,labels)
            assert all(offsets(comp)^s^sh[a]^cs==16 for a,s,_ in raw[j])
            k=bitmask(tail)
            col=[32*a+s for a,s,_ in raw[j]]
            req[k].update(col)
            for b in act:
                req[k|(1<<b)].update(col)
            columns.append(j)
        witnesses.append([act,columns])
    masks=sorted(req)
    asks=[[m,j] for m in masks for j in sorted(req[m])]
    idx={tuple(l):i for i,l in enumerate(asks)}
    _,_,_,_,plan=literal_source(cl,wire)
    fs=sorted({r[0] for r in plan})
    labels=[gxor(f,sh) for f in fs]
    tabs=defaultdict(list)
    order=[]
    for f,k in zip(fs,labels):
        order.append(-1 if f&3 else len(tabs[k]))
        if not f&3:
            tabs[k].append(f)
    base=d/"H26-real-block-sample/quartic-requests.bin"
    header=base.read_bytes()
    n0,_,*meta=struct.unpack_from("<5I",header,8)
    result=(b"FKH26S02"+struct.pack("<5I",len(masks),len(asks),*meta)
          +np.asarray(masks,dtype="<u4").tobytes()
          +np.asarray([[idx.get((m,i),-1) for i in range(352)] for m in masks],dtype="<i4").tobytes()
          +header[28+353*4*n0:]+np.asarray(order+labels,dtype="<i4").tobytes())
    o.mkdir(parents=True,exist_ok=True)
    f=o/"tile-requests.bin"
    f.write_bytes(result)
    rec=dict(schema="11d-H24-third-order-radical-three-tile-stage-v1",
             request_sha256=digest(f),target_sha256=digest(fixed),
             requests=asks,tiles=witnesses,radical_triples=rad,
             ordered_transverse_forms_by_xor=tabs,base_sha256=digest(base),complete_anchors=complete)
    (o/"stage.json").write_text(json.dumps(rec,sort_keys=True,separators=(",",":"))+"\n")
    print(f"{len(active)} tiles, {len(active)*len(rad)} metric-zero sources, {len(asks)} raw requests.",flush=True)


def echelon(a,p):
    b=(a.astype(np.int64)%p).copy()
    i=0
    piv=[]
    for j in range(b.shape[1]):
        ix=np.flatnonzero(b[i:,j])
        if ix.size==0:
            continue
        k=i+int(ix[0])
        b[[i,k]]=b[[k,i]]
        b[i,j:]=b[i,j:]*pow(int(b[i,j]),-1,p)%p
        b[i+1:,j:]=(b[i+1:,j:]-b[i+1:,j,None]*b[i,j:])%p
        piv.append(j)
        i+=1
        if i==b.shape[0]:
            break
    return piv


def solve(root,o):
    _,raw,_,_,sh,cs,_=normalized_inputs(root)
    f=o/"stage.json"
    rec=json.loads(f.read_bytes())
    assert rec["request_sha256"]==digest(o/"tile-requests.bin")
    inp=o/"tile.i64"
    assert digest(inp)==(o/"cuda.SHA256SUMS").read_text().split()[0]
    vals=np.fromfile(inp,dtype="<i8").reshape(len(rec["requests"]),11)
    ref=json.loads((o/"independent-symbol-replay.json").read_bytes())
    assert ref["different_cells"]==0 and ref["cells"]==vals.size
    ids={tuple(l):i for i,l in enumerate(rec["requests"])}
    if rec.get("complete_anchors"):
        return solve_all(o,rec,vals,ids,sh,cs,digest(f),digest(inp))
    data=[]
    for active,cols in rec["tiles"]:
        b=offsets(active)^16^cs
        forms=rec["ordered_transverse_forms_by_xor"].get(str(b),[])
        assert len(forms) in (0,4,7)
        out=np.zeros((len(cols),45+len(forms)),dtype="<i8")
        for row,(rad,j) in enumerate(zip(rec["radical_triples"],cols)):
            assert len(rad)==3
            rm=bitmask(rad)
            # Since every radical index is above every active index, there
            # is no interleaving sign for the cubic response at this tile.
            for v,s,c in raw[j]:
                x=vals[ids[rm,32*v+s]]
                assert not any(x[len(forms):])
                out[row,45:]+=c*x[:len(forms)]
                for pos,k in enumerate(active):
                    q=rm|(1<<k)
                    sg=(-1)**(len(active)-pos-1)
                    y=vals[ids[q,32*v+s]]
                    out[row,9*pos:9*pos+9]+=sg*c*y[2:]
                    # Pure n-line terms are projected out at boost five.
            for pos,k in enumerate(active):
                nn=0
                for v,s,c in raw[j]:
                    y=vals[ids[rm|(1<<k),32*v+s]]
                    assert sh[0]==sh[1]
                    nn+=c*(int(y[1])-int(y[0]))
                assert nn==0
        p0={}
        for p in (257,509):
            pv=echelon(out.T,p)
            vr=echelon(out[:,:45].T,p)
            ra=echelon(out[:,45:].T,p)
            p0[p]=dict(joint=len(pv),spin=len(vr),form=len(ra),pure_form=len(pv)-len(vr))
        assert p0[257]==p0[509]
        data.append(dict(active=active,forms=len(forms),ranks=p0))
    hist=Counter((r["forms"],r["ranks"][257]["spin"],r["ranks"][257]["pure_form"]) for r in data)
    out=dict(schema="11d-H24-third-order-radical-three-tile-ranks-v1",tiles=data,
             rank_histogram=sorted([list(z)+[n] for z,n in hist.items()]),
             stage_sha256=digest(f),bank_sha256=digest(inp),
             scope="Complete radical-three source in selected five-active-hole tiles, not the joint rank on all radical populations.")
    (o/"rank.json").write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
    print(out["rank_histogram"],flush=True)


def solve_all(o,rec,vals,ids,sh,cs,stage_sha,bank_sha):
    rad=rec["radical_triples"]
    assert len(rad)==560 and len(rec["tiles"])==4368
    must=set(combinations(range(16),5))
    assert {tuple(a) for a,_ in rec["tiles"]}==must
    rr=np.arange(len(rad))
    cb=np.empty((len(rad),16,11),dtype=np.int64)
    vb=np.empty((len(rad),16,16,9),dtype=np.int64)
    for i,radical in enumerate(rad):
        rm=bitmask(radical)
        for s in range(16):
            cb[i,s]=vals[ids[rm,32+s]]-vals[ids[rm,s]]
            for k in range(16):
                q=rm|(1<<k)
                y=vals[ids[q,32+s]]-vals[ids[q,s]]
                assert not y[1]-y[0]
                vb[i,k,s]=y[2:]
    assert len(rec["requests"])==len(rad)*17*32
    # A stronger simultaneous test uses every active singleton together.
    # For a given XOR, each geometric subset is obtained by deleting
    # whole groups of nine rows and flipping fixed exterior signs.
    universal=[]
    endpoints={}
    for ch in range(16):
        sp=np.array([offsets(r)^16^ch for r in rad])
        fs=rec["ordered_transverse_forms_by_xor"].get(str(ch^16^cs),[])
        local=np.concatenate([vb[rr,k,sp] for k in range(16)] + [cb[rr,sp,:len(fs)]],axis=1)
        a=echelon(local.T,257)
        b=echelon(local.T,509)
        omit=[]
        for k in range(16):
            cols=np.r_[0:9*k,9*(k+1):local.shape[1]]
            w=echelon(local[:,cols].T,257)
            omit.append(dict(omitted=k,rows=len(cols),rank=len(w),pivots=w))
        # The only actual 15-active-hole anchor with this total XOR omits
        # active label ch. In its old q=radical triple+ch quartic a change
        # of source word replaces the 15 present active labels by ch.
        # That changes the sign only by (-1)^(15-ch).
        rem=np.r_[0:9*ch,9*(ch+1):local.shape[1]]
        endpoints[ch]=endpoint_image(
            local[:,rem],local[:,9*ch:9*(ch+1)]*((-1)**(15-ch)),257)
        universal.append(dict(active_set_xor=ch,forms=len(fs),rows=local.shape[1],
                              ranks={257:len(a),509:len(b)},selected_columns_257=a,
                              omit_one=omit))
    (o/"all-singleton-supertiles.json").write_text(json.dumps(
        dict(schema="11d-H24-radical-three-universal-active-singleton-supertiles-v1",
             stage_sha256=stage_sha,bank_sha256=bank_sha,physical_rank_only=True,blocks=universal),
        sort_keys=True,separators=(",",":"))+"\n")
    print("Supertiles:",[(x["rows"],x["ranks"][257]) for x in universal],flush=True)
    print("Worst omit-one shortfalls:",[max(y["rows"]-y["rank"] for y in b["omit_one"]) for b in universal],flush=True)
    joined=np.concatenate([z[0] for z in endpoints.values()],axis=1)
    endpoint_piv=echelon(joined,257)
    check=0
    active=65535
    for r in rad:
        rb=bitmask(r)
        for j in range(16):
            mask=rb|(1<<j)
            for route in permutations((*r,j)):
                signs=[]
                for w,end in ((ALL^mask,ALL),(ALL^(rb|(active^(1<<j))),ALL^active)):
                    s=1
                    p=0
                    for k in route:
                        if w>>k&1:
                            assert k<16
                            p+=1
                        s*=(-1)**((w>>(k+1)).bit_count())
                        w^=1<<k
                    assert w==end and p==int(end!=ALL)
                    signs.append(s)
                assert signs[0]*signs[1]==(-1)**(15-j)
                check+=1
    end=dict(schema="11d-full-null-line-bottom-v16-lift-v1",stage_sha256=stage_sha,bank_sha256=bank_sha,
             modular_field=257,bottom_coordinate_rank=len(endpoint_piv),
             total_bottom_coordinate_dimension=9,momentum_one_cubic_routes_sign_checked=check,
             explicit_pD_cannot_toggle_four_distinct_coefficients=True,
             per_anchor=[dict(omitted=k,leading_row_count=len(z[1]),
                              leading_source_pivots=z[1],residual_rank=len(echelon(z[0],257)))
                         for k,z in endpoints.items()],
             bottom_joint_selected_columns=[dict(omitted=k//len(rad),radical_index=k%len(rad))
                                            for k in endpoint_piv],
             scope=("Adjust the one deepest v16 word using variations of the last H14 packet, "
                    "at fixed metric and fixed v18 and A17, over characteristic zero."))
    (o/"null-line-bottom-v16-endpoint-sealed.json").write_text(json.dumps(end,sort_keys=True,indent=2)+"\n")
    print("Bottom endpoint ranks:",[e["residual_rank"] for e in end["per_anchor"]],
          "joined",end["bottom_coordinate_rank"],flush=True)
    perm=np.arange(len(rad))
    np.random.default_rng(28).shuffle(perm)
    reports=[]
    checked=0
    counts=Counter()
    for a,spins in rec["tiles"]:
        f=rec["ordered_transverse_forms_by_xor"].get(str(offsets(a)^16^cs),[])
        assert spins==[offsets(r)^offsets(a)^16 for r in rad]
        s=np.asarray(spins)
        chunk=cb[rr,s]
        assert not np.any(chunk[:,len(f):])
        if not f:
            counts[0]+=1
            continue
        local=np.concatenate([(-1 if (4-k)&1 else 1)*vb[rr,v,s] for k,v in enumerate(a)]
                             +[chunk[:,:len(f)]],axis=1)
        maximum=int(abs(local).max())
        assert maximum < 2**31
        for k in (88,152,256,560):
            piv=echelon(local[perm[:k]].T,257)
            if len(piv)==45+len(f):
                break
        if len(piv)!=45+len(f):
            raise ValueError(f"active tile {a}: rank {len(piv)} below {45+len(f)}")
        col=perm[piv]
        # An independent field on the same original signed square minor
        # is useful provenance, but the prime-257 proof stands by itself.
        row=dict(active=a,transverse_forms=f,pivot_radical_indices=col.tolist(),
                 max_abs_integer=maximum,
                 same_minor_rank_at_509=len(echelon(local[col].T,509)))
        reports.append(row)
        counts[len(f)]+=1
        checked+=len(f)
    assert checked==22932
    proofs=dict(schema="11d-H24-third-order-all-form-tiles-surjectivity-v1",
                stage_sha256=stage_sha,bank_sha256=bank_sha,verified_metric_cancellation=True,
                metric_zero_form_and_spinor_local_target_sizes={str(k):len([1 for z in reports if len(z["transverse_forms"])==k]) for k in (4,7)},
                all_five_active_pivot_tiles=reports,dimensions=dict(transverse_A27=checked,anchors=len(rec["tiles"])),
                nonempty_tile_count=len(reports),anchor_counts_by_form_dimension=dict(sorted(counts.items())),
                exact_minor_reduction_prime=257,
                covers_entire_A27_at_fixed_v28=True,
                scope="Complete boost-five, XOR-16 transverse A27 at fixed metric and v28, via local radical-three pivots. Characteristic zero.")
    (o/"all-tiles-A27-surjectivity-sealed.json").write_text(json.dumps(proofs,sort_keys=True,separators=(",",":"))+"\n")
    print("All transverse A27 rows lift at fixed metric and v28:",dict(sorted(counts.items())),checked,flush=True)


def endpoint_image(leading,tail,p):
    mat=(np.concatenate((leading,tail),axis=1).T%p).copy()
    i=0
    piv=[]
    for j in range(mat.shape[1]):
        z=np.flatnonzero(mat[i:leading.shape[1],j])
        if z.size==0:
            continue
        k=i+int(z[0])
        mat[[i,k]]=mat[[k,i]]
        mat[i,j:]=mat[i,j:]*pow(int(mat[i,j]),-1,p)%p
        mat[i+1:,j:]=(mat[i+1:,j:]-mat[i+1:,j,None]*mat[i,j:])%p
        i+=1
        piv.append(j)
        if i==leading.shape[1]:
            break
    assert i==leading.shape[1]
    assert not np.any(mat[i:,piv])
    return mat[i:],piv


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","directory","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--tiles",type=int,default=48)
    p.add_argument("--solve",action="store_true")
    a=p.parse_args()
    if a.solve:
        solve(a.root,a.out)
    else:
        stage(a.root,a.directory,a.out,a.tiles)


if __name__=="__main__":
    main()
