#!/usr/bin/env python3
"""Reduced physical A3 obstruction and one-radical-deficit socle trial."""

import argparse
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
import json
import struct
from functools import lru_cache
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from probe_frozen_null_next_frame_hook import load_rows
from solve_descendant_prolongations import add, axpy, echelon, kernel_maps
from solve_descendant_reduced_null_module import FIBRES,dot,terms,psi_embedding
from verify_descendant_prolongation_certificate import sha
from verify_descendant_reduced_null_physical import build_metric_rows
from verify_primitive_curvature_local_resolution import clifford


def paths(root):
    d=root/"physical-fk-unchanged-descendant-prolongation-20261119"
    p=root/"physical-fk-pure-primitive-source-20261119"
    q=root/"physical-dual-typed-first-local-gauge-20261119"
    return {"seed":d/"reduced-null-minimal-module.json",
            "descendant":d/"prolongation-null-fixture.json",
            "clifford":p/"null-clifford-section-complete-fixture.json",
            "physical":d/"null-rational-maps-and-minors.json",
            "verified":d/"reduced-null-physical-module-verification-v2.json",
            "null_gauge":q/"undressed-gauge-null-cone-20261119.json",
            "geometry":p/"null-metric-clifford-fixture.json"}


def physical_fields(fs, data):
    d,c,p,seed=(data[k] for k in ("descendant","clifford","physical","seed"))
    assert seed["input_sha256"]=={fs[k].name:sha(fs[k]) for k in ("descendant","clifford","physical")}
    assert seed["global_kernel_dimension_upper_bound"]==len(seed["exact_solutions"])==1
    assert data["verified"]["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    assert data["null_gauge"]["fourform_witness_momentum_degree"]==1
    _,forms,expr,_=terms(d,c,p)
    _,coord=psi_embedding(d,p)
    psi=[{} for _ in range(FIBRES)]
    for m,k,a,b,x,y in seed["exact_solutions"][0]["psi_seeds"]:
        psi[m][k]=(Q(a,b),Q(x,y))
    ha=list(combinations_with_replacement(range(2,11),2))
    h_rows=build_metric_rows(c,coord,ha)[0]
    h=[{ha[j]:z for j,row in enumerate(h_rows) if any(z:=dot(row,psi[m^1]))}
       for m in range(256)]
    A=[{forms[j]:z for j,row in enumerate(expr[0]) if any(z:=dot(row,psi[m^1]))}
       for m in range(256)]
    assert all(not (h[m] or A[m]) for m in range(256) if m.bit_count()%2)
    assert A[3][(1<<2)|(1<<4)|(1<<6)]==(Q(0),Q(-1))
    assert all(not (mask&3) for a in A for mask in a)
    v=[{k:z for k,row in enumerate(coord) if any(z:=dot(row,p))} for p in psi]
    return h,A,v


def gamma_word(gamma,word,s):
    f=1
    for a in reversed(word):
        s,x=gamma[a][s]
        f*=x
    return s,f


def invariant_trial_bank(cl,labels,h,A):
    gamma=cl["gamma_columns"]
    # r indexes the omitted radical, and its complement eta_hat_r
    # is oriented so eta_r wedge eta_hat_r is the unit volume.
    ht={(v,s):j for j,(v,s,_,_) in enumerate(labels)}
    scale=lcm(*(c.denominator for bundle in (h,A) for fibre in bundle
                for z in fibre.values() for c in z))
    fields=np.zeros((144,16,256,3,2),dtype=np.int64)
    for m in range(256):
        for (i,j),v in h[m].items():
            pairs=[(i,j),(j,i)] if i!=j else [(i,j)]
            for a,b in pairs:
                for r in range(16):
                    s,sign=gamma_word(gamma,(b,),r+16)
                    fields[ht[a,s],r,m,0]+=np.array([int(scale*sign*x) for x in v])
        for mask,z in A[m].items():
            axes=tuple(i for i in range(2,11) if mask>>i&1)
            assert len(axes)==3
            for index,i in enumerate(axes):
                rest=tuple(a for a in axes if a!=i)
                for r in range(16):
                    s,sign=gamma_word(gamma,rest,r+16)
                    f=sign*(-1)**index
                    fields[ht[i,s],r,m,1]+=np.array([int(scale*f*x) for x in z])
            for i in range(2,11):
                if i in axes:
                    continue
                for r in range(16):
                    s,sign=gamma_word(gamma,(i,*axes),r+16)
                    fields[ht[i,s],r,m,2]+=np.array([int(scale*sign*x) for x in z])
    assert all(np.any(fields[:,:,:,j]) for j in range(3))
    return fields,scale


def verify_gamma_intertwiner(cl):
    gamma=cl["gamma_columns"]
    seen=0
    for a,b in combinations(range(2,11),2):
        for c in range(2,11):
            for s in range(16,32):
                q,r=gamma_word(gamma,(a,b,c),s)
                t,u=gamma_word(gamma,(c,a,b),s)
                out={}
                out[q]=out.get(q,0)+r
                out[t]=out.get(t,0)-u
                out={k:v for k,v in out.items() if v}
                expected={}
                if b==c:
                    d,g=gamma[a][s]
                    expected[d]=2*g
                elif a==c:
                    d,g=gamma[b][s]
                    expected[d]=-2*g
                assert out==expected
                seen+=1
    return seen


def metric_trials(root,data,h,A):
    names,labels,_,rows=load_rows(root,derivatives=32)
    assert data["geometry"]==json.loads(names["metric"].read_bytes())
    field,scale=invariant_trial_bank(data["clifford"],labels,h,A)
    n=len(labels)
    bounds=max(int(np.abs(field).max()),1)
    out15=np.zeros((66,16,256,3,2),dtype=np.int64)
    out16=np.zeros((66,256,3,2),dtype=np.int64)
    odeps=[]
    Fpar=np.array([(-1)**x.bit_count() for x in range(256)],dtype=np.int64)
    for i,row in enumerate(rows):
        coeff={k:Q(v) for k,v in row.items() if k<32*n}
        odeps.append(lcm(*(v.denominator for v in coeff.values())))
    common=lcm(*odeps)
    for i,row in enumerate(rows):
        bound=0
        for k,coefficient in row.items():
            d,j=divmod(k,n)
            if d>=32:
                continue
            coefficient=int(common*coefficient)
            bound+=abs(coefficient)*bounds
            assert bound<2**62
            if d<16:
                dst,re,im=action((d,))
                z=field[j][:,dst]
                zr,zi=z[:,:,:,0],z[:,:,:,1]
                re,im=re[None,dst,None],im[None,dst,None]
                out15[i,:,:,:,0]+=coefficient*(re*zr-im*zi)
                out15[i,:,:,:,1]+=coefficient*(re*zi+im*zr)
            else:
                out16[i]+=coefficient*Fpar[:,None,None]*field[j,d-16]
    il={tuple(a):j for j,a in enumerate(data["geometry"]["h_component_labels"])}
    def quotient(v):
        out=[]
        for a,b in combinations_with_replacement(range(1,11),2):
            if a>1:
                out.append(v[il[a,b]])
            elif b>1:
                out.append(v[il[a,b]]-v[il[0,b]])
            else:
                out.append(v[il[1,1]]-2*v[il[0,1]]+v[il[0,0]])
        return np.array(out)
    q15,q16=quotient(out15),quotient(out16)
    return q15,q16,field,scale,common,labels,out15.shape,out16.shape


def exact_rank(*payloads,columns=3):
    unique=set()
    for v in payloads:
        for one in v.reshape(-1,columns,2):
            if not one.any():
                continue
            r,i=one.T.tolist()
            unique.add(tuple(r+[-z for z in i]))
            unique.add(tuple(i+r))
    rank=len(echelon({j:z for j,z in enumerate(row) if z} for row in sorted(unique)))
    assert not rank%2
    return rank//2


def matter_top(root,data,field,labels,A,scale):
    p=root/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    assert sha(p)=="39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    wire=p.read_bytes()
    assert wire[:8]==b"FKSTRA31"
    assert (len(wire)-12)//28==struct.unpack_from("<i",wire,8)[0]
    g=data["clifford"]["gamma_columns"]
    ch=data["clifford"]["C_inverse_columns"]
    by_axis=[[] for _ in range(11)]
    for col,(v,s,t,w) in enumerate(labels):
        by_axis[v].append((s,col,2))
        by_axis[0].append((t,col,w))
        by_axis[1].append((t,col,w))

    @lru_cache(None)
    def G(mask,s):
        j,c=ch[s]
        w,x=gamma_word(g,tuple(a for a in range(11) if mask>>a&1),j)
        return w,-c*x*(-1 if mask&1 else 1)

    # Only the coefficient of the top exterior radical volume and
    # entirely transverse A is needed to decide this first lift gate.
    groups={}
    nominal=0
    for mask,kind,k,l,v,a,b in struct.iter_unpack("<7i",wire[12:]):
        if mask&3 or kind==2 or (kind==1 and a not in (0,1)):
            continue
        for s,j,w in by_axis[v]:
            f,x=G(l,s)
            if kind==1:
                if f>=16:
                    add(groups,(mask,j,f-16,0),w*b*x)
                    nominal+=1
                continue
            for e in range(32):
                d,c=G(k,e)
                seq=(d,e,f)
                rs=[t for t,y in enumerate(seq) if y>=16]
                if len(rs)!=1:
                    continue
                r=rs[0]
                active=[y for y in seq if y<16]
                sign=(-1)**((2-r)+int(active[0]<active[1]))
                code=(1<<active[0])^(1<<active[1])
                add(groups,(mask,j,seq[r]-16,code),2*w*b*x*c*sign)
                nominal+=1
    forms=sorted(sum(1<<i for i in axes) for axes in combinations(range(2,11),3))
    fi={q:j for j,q in enumerate(forms)}
    out=np.zeros((84,256,3,2),dtype=np.int64)
    px=np.array([(-1)**m.bit_count() for m in range(256)],dtype=np.int64)
    cap=max(abs(int(field.min())),abs(int(field.max())))
    cmax=sum(abs(v) for v in groups.values())*cap
    assert cmax<2**63
    for (mask,j,r,word),c in groups.items():
        seq=tuple(d for d in range(15,-1,-1) if word>>d&1)
        src,pr,pi=action(seq)
        vec=field[j,r,src]
        pr=(c*pr[src]*px[src])[:,None]
        pi=(c*pi[src]*px[src])[:,None]
        out[fi[mask],:,:,0]+=pr*vec[:,:,0]-pi*vec[:,:,1]
        out[fi[mask],:,:,1]+=pr*vec[:,:,1]+pi*vec[:,:,0]
    # Compare all components with the unique equivariant physical A line.
    target=np.zeros((84,256,2),dtype=np.int64)
    for m,z in enumerate(A):
        for mask,(a,b) in z.items():
            target[fi[mask],m]=(int(scale*a),int(scale*b))
    i=fi[84] # index of transverse 246
    assert target[i,3,1]==-scale and target[i,3,0]==0
    ratios=[]
    for col in range(3):
        a,b=map(int,out[i,3,col])
        rat=(Q(-b,scale),Q(a,scale))
        rr,ri=rat
        for row in (0,1):
            # Scale away the denominator before comparing integers.
            den=lcm(rr.denominator,ri.denominator)
            r=int(rr*den)
            x=int(ri*den)
            expected=(target[:,:,0]*r-target[:,:,1]*x if row==0 else
                      target[:,:,1]*r+target[:,:,0]*x)
            assert np.array_equal(expected,den*out[:,:,col,row]),(col,row)
        ratios.append(list(map(str,rat)))
    return out,{"strict_plan_sha256":sha(p),"all_transverse_target_checks":84*256*3,
                "raw_single_radical_terms":nominal,"canonical_terms":len(groups),
                "accumulation_bound":cmax,
                "transverse_A3_output_ratios_after_removing_common_phase":ratios}


def gravitino_top(root,data,field,labels,v,scale):
    # Rarita top weight +1 has precisely one copy of the physical 128
    # (the two longitudinal / gamma-trace alternatives are spinors 16).
    # Compare a nonzero equivalent spinor component over all Fock states.
    m0,k=next((m,k) for m,q in enumerate(v) for k,z in q.items() if k//32>=1 and any(z))
    target=(1<<(k//32+1),k%32)
    p=root/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    assert sha(p)=="39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    wire=p.read_bytes()
    assert wire[:8]==b"FKSTRA31"
    cl=data["clifford"]
    g,ch=cl["gamma_columns"],cl["C_inverse_columns"]
    t=lambda x:clifford(g,x,False)
    w=lambda x:clifford(g,x,True)
    psi_rows={}
    for axes in combinations(range(11),3):
        m=sum(1<<a for a in axes)
        ds=[]
        for d,(s,c) in enumerate(ch):
            tw=t(t({(m,s):c}))
            coeff=-15*tw.get(target,0)+w(t(tw)).get(target,0)
            if coeff:
                ds.append((d,coeff))
        assert len(ds)<=1
        if ds: psi_rows[m]=ds[0]

    by=[[] for _ in range(11)]
    for j,(v_,s,r,c) in enumerate(labels):
        by[v_].append((s,j,2))
        by[0].append((r,j,c))
        by[1].append((r,j,c))

    @lru_cache(None)
    def G(mask,s):
        j,c=ch[s]
        w_,x=gamma_word(g,tuple(a for a in range(11) if mask>>a&1),j)
        return w_,-c*x*(-1 if mask&1 else 1)

    def word(seq):
        rs=[j for j in range(len(seq)) if seq[j]>=16]
        if len(rs)!=1:
            return
        t=rs[0]
        a=[x for x in seq if x<16]
        mult=(-1)**(len(seq)-1-t+sum(x<y for i,x in enumerate(a) for y in a[i+1:]))
        mask=0
        for d in a:
            mask^=1<<d
        return seq[t]-16,mask,mult

    @lru_cache(None)
    def ordered(seq):
        return word(seq)

    terms={}
    for mask,kind,k_,l,v_,a,b in struct.iter_unpack("<7i",wire[12:]):
        if mask not in psi_rows or kind==2 or (kind==1 and a not in (0,1)):
            continue
        q,z=psi_rows[mask]
        for s,j,c in by[v_]:
            f,x=G(l,s)
            if kind==1:
                item=ordered((q,f))
                if item:
                    r,m,phase=item
                    add(terms,(j,r,m),b*c*x*z*phase)
            else:
                for e in range(32):
                    d,y=G(k_,e)
                    item=ordered((q,d,e,f))
                    if item:
                        r,m,phase=item
                        add(terms,(j,r,m),2*b*c*x*y*z*phase)
    cap=max(abs(int(field.min())),abs(int(field.max())))
    bound=sum(abs(x) for x in terms.values())*cap
    assert bound<2**63
    px=np.array([(-1)**m.bit_count() for m in range(256)],dtype=np.int64)
    out=np.zeros((256,3,2),dtype=np.int64)
    for (j,r,mask),c in terms.items():
        seq=tuple(d for d in range(15,-1,-1) if mask>>d&1)
        src,pr,pi=action(seq)
        vec=field[j,r,src]
        pr=(c*pr[src]*px[src])[:,None]
        pi=(c*pi[src]*px[src])[:,None]
        out[:,:,0]+=pr*vec[:,:,0]-pi*vec[:,:,1]
        out[:,:,1]+=pr*vec[:,:,1]+pi*vec[:,:,0]

    # D_raw=sqrt(i)*d; the common i/2 normalization of the A output
    # was already stripped. The emitted Rarita split contributes /540,
    # and the normalized physical psi is -2 v in the same conventions.
    physical=np.array([[-1080*int(scale*x) for x in q.get(k,(0,0))] for q in v],
                      dtype=np.int64)
    pp=physical[m0]
    assert pp.any()
    ratios=[]
    def div(a,b):
        x,y=a
        z,w=b
        d=z*z+w*w
        return Q(x*z+y*w,d),Q(y*z-x*w,d)
    for c in range(3):
        r,im=div(out[m0,c].tolist(),pp.tolist())
        d=lcm(r.denominator,im.denominator)
        x,y=int(r*d),int(im*d)
        expected=np.stack((x*physical[:,0]-y*physical[:,1],
                           x*physical[:,1]+y*physical[:,0]),axis=1)
        assert np.array_equal(d*out[:,c],expected)
        ratios.append((r,im))
    return out,{"Rarita_output_selector":{"Fock_state":m0,"vector_axis":k//32+1,"spinor":k%32},
                "selector_Fock_coordinates_checked":256*3,"canonical_terms":len(terms),
                "strict_Rarita_output_ratios_after_removing_common_phase":[list(map(str,x)) for x in ratios],
                "normalization":"Shared A factor i/2 removed; d_raw/sqrt(i); strict Rarita projection is (-15 I+WT)T2/540; compare psi_raw/sqrt(i)=-2 v.",
                "signed_accumulation_bound":bound}


def normalized_solution(q15,q16,atest,ptest):
    A=[[Q(x) for x in y] for y in atest["transverse_A3_output_ratios_after_removing_common_phase"]]
    psi=[[Q(x) for x in y] for y in ptest["strict_Rarita_output_ratios_after_removing_common_phase"]]
    rows=set()
    for v in (q15,q16):
        for y in v.reshape(-1,3,2):
            if y.any():
                rows.add(tuple(map(tuple,y.tolist())))
    triples=[(a,[0,0]) for a in sorted(rows)]
    triples += [(A,[1,0]),(psi,[1,0])]
    mat=[]
    for a,(x,y) in triples:
        r,i=zip(*a)
        for row,b in ((r+tuple(-c for c in i),x),(i+r,y)):
            mat.append({k:c for k,c in enumerate(row+(-b,)) if c})
    p=echelon(mat)
    if 6 in p:
        return {"normalized_simultaneous_matter_lift":False,"exact_rank_realification_augmented":len(p),
                "exact_rank_realification":len(echelon({k:v for k,v in z.items() if k<6} for z in mat))}
    free,ker=kernel_maps(p,7)
    vals=[ker[k].get(6,0) for k in range(7)]
    assert vals[6]==1 and all(sum(c*vals[k] for k,c in q.items())==0 for q in mat)
    return {"normalized_simultaneous_matter_lift":True,"exact_rank_realification_augmented":len(p),
            "exact_rank_realification":len(p),"remaining_complex_parameters":(len(free)-1)//2,
            "witness_input_coefficients_with_shared_phase_removed":[[str(vals[k]),str(vals[k+3])] for k in range(3)]}


def metric_trials_and_matter(root,data,h,A,v):
    q15,q16,field,scale,common,labels,shape15,shape16=metric_trials(root,data,h,A)
    out,atest=matter_top(root,data,field,labels,A,scale)
    psi,ptest=gravitino_top(root,data,field,labels,v,scale)
    details={"target_grade":29,"comparison_columns":["Gamma^j h_ij","Gamma^[jk] A_ijk",
                                                   "Gamma^[ijkl] A_jkl"],
             "present_source_radical_degree":15,
             "literal_metric_shape_at_degree15":list(shape15),
             "literal_metric_shape_at_degree16":list(shape16),
             "integer_input_scale":scale,"integer_metric_scale":common,
             "metric_class_rank_phase_Qi_degree15":exact_rank(q15),
             "metric_class_rank_phase_Qi_degree16":exact_rank(q16),
             "combined_metric_class_rank_Qi":exact_rank(q15,q16),
             "combined_metric_and_top_A3_rank_Qi":exact_rank(q15,q16,out),
             "top_matter_replay":atest,
             "top_Rarita_replay":ptest,
             "relative_normalization_test":normalized_solution(q15,q16,atest,ptest),
             "selected_whole_scope":"Three Spin(9) invariant source choices at grade 29 with radical degree at least 15, for the fixed strict weight-three A3 branch."}
    return details


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    fs=paths(a.results)
    d={k:json.loads(f.read_bytes()) for k,f in fs.items()}
    h,A,v=physical_fields(fs,d)
    out={"schema":"11d-frozen-physical-A3-socle-head-v1",
         "input_sha256":{k:sha(f) for k,f in fs.items()},
         "Spin9_gamma_intertwiner_cells":verify_gamma_intertwiner(d["clifford"]),
         "target_transverse_A246_Fock3":["0","-1"],
         "socle_only_physical_A3_preimage_excluded":True,
         "first_radical_deficit_trial":metric_trials_and_matter(a.results,d,h,A,v),
         "scope":"Reduced or radical-annihilated heads are excluded for all regular vector-compatible three-form maps. The degree-15 trial uses the fixed homogeneous strict extraction; degrees 13 and 14 are not checked."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
