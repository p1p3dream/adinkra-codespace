#!/usr/bin/env python3
"""Compare the actual routed highest-hook readouts with the physical full-null lift."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from replay_frozen_full_null_physical_lift import read_trial_coefficients,PARITY,PLAN_SHA
from solve_descendant_prolongations import add
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word,metric_trials,paths,physical_fields


def rotation(gamma,mode):
    """Return a signed vector rotation and an integer lift on both spin slots."""
    vv=list((a,1) for a in range(11))
    if mode=="identity":
        return vv,[{s:1} for s in range(32)],1
    if mode=="reverse":
        vv[1],vv[2]=(1,-1),(2,-1)
        terms=[((1,2),1)]
        scale=1
    else:
        assert mode=="swap"
        vv[1],vv[2],vv[3]=(2,1),(1,1),(3,-1)
        terms=[((1,3),1),((2,3),-1)]
        scale=2
    S=[]
    for s in range(32):
        img={}
        for word,c in terms:
            q,z=gamma_word(gamma,word,s)
            add(img,q,c*z)
        S.append(img)
    for d in range(32):
        for s in range(32):
            assert sum(c*S[s].get(t,0) for t,c in S[d].items())==scale*int(d==s)
    for a,(v,c) in enumerate(vv):
        for s in range(32):
            q,x=gamma[a][s]
            r={}
            for h,y in S[s].items():
                k,z=gamma[v][h]
                add(r,k,c*y*z)
            assert {j:x*y for j,y in S[q].items()}==r
    return vv,S,scale


def verify_bracket(rotation,cl,translation):
    vv,S,scale=rotation
    old=cl["D_bracket_imaginary_coefficients"]
    Cinv=cl["C_inverse_columns"]
    for s,img in enumerate(S):
        k,w=Cinv[s]
        q={z:d*w for z,d in S[k].items()}
        y={}
        for j,x in img.items():
            z,n=Cinv[j]
            add(y,z,x*n)
        assert q==y
    p=[0]*11
    for a in (0,1):
        b,c=vv[a]
        p[b]=c
    for s,(r,c) in enumerate(Cinv):
        for t,(u,d) in enumerate(Cinv):
            expected=c*d*sum(x*y for x,y in zip(p,translation[r][u],strict=True))
            transformed=sum(S[k].get(s,0)*S[l].get(t,0)*old[k][l]
                            for k in range(16) for l in range(16) if old[k][l])
            assert transformed==expected*scale
    return p


def pullback(section,rot):
    vv,S,scale=rot
    byi={}
    for d,hs,vec,r,a,j,b in section["matched_lower_rows"]:
        real,imag=Q(r,a),Q(j,b)
        byi[d,hs,vec]=(real,imag)
    out={}
    for d,pd in enumerate(S):
        for h,ph in enumerate(S):
            for v,(ev,g) in enumerate(vv):
                for nd,c in pd.items():
                    for nh,w in ph.items():
                        x,y=byi.get((nd,nh,ev),(0,0))
                        f=Q(g*c*w,scale)
                        add(out,(d,h,v,0),x*f)
                        add(out,(d,h,v,1),y*f)
    result={}
    for (d,h,v,q),x in out.items():
        if (d,h,v) not in result:result[d,h,v]=[Q(0),Q(0)]
        result[d,h,v][q]=x
    return result


def matter_bank(labels,field):
    raw={}
    for j,(v,s,t,c) in enumerate(labels):
        for a,b,z in ((v,s,2),(0,t,c),(1,t,c)):
            if (a,b) not in raw:
                raw[a,b]=np.zeros(field[j].shape,dtype=np.int64)
            raw[a,b]+=z*field[j]
    return raw


def evaluate(rows,field):
    shape=next(iter(field.values())).shape
    assert shape==(16,256,2)
    y15=np.zeros(shape,dtype=np.int64)
    y16=np.zeros((256,2),dtype=np.int64)
    den=lcm(*(x.denominator for z in rows.values() for x in z))
    bound=0
    for (d,s,v),x in rows.items():
        if (v,s) not in field:
            continue
        x,y=[int(c*den) for c in x]
        z=field[v,s]
        bound+=int(np.abs(z).max())*(abs(x)+abs(y))
        assert bound<2**63
        if d<16:
            dst,pr,pi=action((d,))
            g=z[:,dst,:]
            r,i=g[:,:,0],g[:,:,1]
            a,b=pr[dst].reshape(1,256),pi[dst].reshape(1,256)
            rr,ri=r*a-i*b,r*b+i*a
            y15[:,:,0]+=x*rr-y*ri
            y15[:,:,1]+=x*ri+y*rr
        else:
            g=z[d-16]*PARITY[:,None]
            y16[:,0]+=x*g[:,0]-y*g[:,1]
            y16[:,1]+=x*g[:,1]+y*g[:,0]
    return y15,y16,den,bound


def highest_frame_zero_metric_class(metric,Cinv,s,m):
    # H^1=e_s and H^0=-e_s are one oriented high frame coordinate;
    # the normalized source is supported on a single active Fock state.
    h={}
    t,c=Cinv[s]
    for d,j,(rn,rd,im,id_) in metric["typed_H_columns"][t]:
        if d>=16:continue
        dst,pr,pi=action((d,))
        r,i=Q(rn,rd),Q(im,id_)
        a,b=int(pr[m]),int(pi[m])
        k=int(dst[m])
        add(h,(j,k,0),c*(r*a-i*b))
        add(h,(j,k,1),c*(r*b+i*a))
    lookup={tuple(p):j for j,p in enumerate(metric["h_component_labels"])}
    l=[lookup[0,0],lookup[0,1],lookup[1,1]]
    assert all(j in l for j,k,h_ in h)
    for k in range(256):
        for z in (0,1):
            assert len({h.get((j,k,z),0) for j in l})==1
    return len(h)


def verify_zero_strict_A_socle(gamma,Cinv,wire,s,m):
    """Direct uncollected strict A3 evaluation on the two raw H entries."""
    assert wire[:8]==b"FKSTRA31"
    assert len(wire)==12+28*struct.unpack_from("<i",wire,8)[0]
    result={}
    contributions=0
    @lru_cache(None)
    def raised(mask,h):
        k,c=Cinv[h]
        d,w=gamma_word(gamma,tuple(a for a in range(11) if (mask>>a)&1),k)
        return d,-w*c*(-1 if mask&1 else 1)

    def emit(mask,seq,c):
        if any(d>=16 for d in seq):
            return
        dst,pr,pi=action(seq)
        dest=int(dst[m])
        add(result,(mask,dest,0),c*int(pr[m]))
        add(result,(mask,dest,1),c*int(pi[m]))

    for mask,kind,k,l,v,axis,c in struct.iter_unpack("<7i",wire[12:]):
        if v not in (0,1) or kind==2:
            continue
        sign=2*v-1
        f,y=raised(l,s)
        if f>=16:
            continue
        if kind==1 and axis in (0,1):
            emit(mask,(f,),c*y*sign)
            contributions+=1
        if kind==0:
            for e in range(16):
                d,x=raised(k,e)
                if d<16:
                    emit(mask,(d,e,f),2*c*x*y*sign)
                    contributions+=1
    assert not result
    return contributions


def invisible_canary(gamma,Cinv,metric,row,wire):
    # The sign of Gamma0 Gamma1 on the raw lower spinor is the negative
    # of its lower-spinor boost weight. Its -1 eigenspace is H at +3
    # after including the raised p vector (H^0=-H^1).
    spins=[s for s in range(32) if gamma_word(gamma,(0,1),s)==(s,-1)]
    assert len(spins)==16
    for s in spins:
        values={}
        for d in range(16):
            a,b=row.get((d,s,1),(0,0))
            u,v=row.get((d,s,0),(0,0))
            add(values,(d,0),a-u)
            add(values,(d,1),b-v)
        if not values:
            continue
        output={}
        for d,h in values:
            dst,pr,pi=action((d,))
            a,b=int(pr[0]),int(pi[0])
            c=values[d,h]
            if h:
                add(output,(int(dst[0]),0),-b*c)
                add(output,(int(dst[0]),1),a*c)
            else:
                add(output,(int(dst[0]),0),a*c)
                add(output,(int(dst[0]),1),b*c)
        assert output
        q,m=min(output)
        return {"free_H_spatial_axis":1,"raw_spinor":s,
                "input_Fock_state":0,"radical_degree":16,
                "metric_nonzero_exact_scalar_cells":highest_frame_zero_metric_class(metric,Cinv,s,0),
                "literal_metric_is_p_outer_p":True,"Riemann_zero":True,
                "raw_strict_A3_terms_contracted":verify_zero_strict_A_socle(gamma,Cinv,wire,s,0),
                "literal_strict_A3_zero":True,"strict_Rarita_zero_from_derivative_of_A3":True,
                "actual_highest_X5_nonzero":True,"output_Fock_state":q,
                "exact_rho5_value":[str(output.get((q,e),0)) for e in (0,1)]}
    return None


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    base=a.results
    geo=base/"physical-dual-typed-first-local-gauge-20261119"
    gf=base/"physical-fk-unchanged-descendant-prolongation-20261119"/"global-translation-20261119.json"
    rf=geo/"highest-post-hook-matched-lower-20261119.json"
    ff=geo/"frozen-full-null-physical-lift-typed-20261119.json"
    tf=geo/"frozen-physical-matter-one-radical-deficit-typed-20261119.json"
    old=geo/"frozen-physical-matter-one-radical-deficit-v2-20261119.json"
    af=base/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    assert sha(af)==PLAN_SHA
    wire=af.read_bytes()
    fs=paths(base)
    d={k:json.loads(v.read_bytes()) for k,v in fs.items()}
    rows=json.loads(rf.read_bytes())["rows"]
    assert [r["Cartesian_support"] for r in rows]==[8,64]
    assert all(r["checked_dual_to_primal_pullback_cells"]==11264 for r in rows)
    f=json.loads(ff.read_bytes())
    assert f["input_sha256"]["normalized_trial"]==sha(tf)
    assert f["all_matter_source_metric_classes_zero"]
    assert f["A3_and_Rarita_top_outputs_exact_physical_classes"]
    trial=json.loads(tf.read_bytes())["first_radical_deficit_trial"]
    NUM,DEN=read_trial_coefficients(trial)
    assert f["matter_input"]["trial_numerators"]==NUM.tolist()
    assert trial["relative_normalization_test"]["remaining_complex_parameters"]==0
    gamma=d["clifford"]["gamma_columns"]
    tr=json.loads(gf.read_bytes())
    assert tr["gamma_columns"]==gamma
    h,A,_=physical_fields(fs,d)
    q15,q16,bank,scale,_,labels,_,_=metric_trials(base,d,h,A)
    old_num,_=read_trial_coefficients(json.loads(old.read_bytes())["first_radical_deficit_trial"])
    def metric_residuals(num):
        n=sum(abs(int(v)) for v in num)
        for x in (q15,q16,bank):
            assert max(abs(int(x.min())),int(x.max()))*n < 2**63
        return [int(np.any(np.einsum("...jp,j->...p",v,num,optimize=False),axis=-1).sum())
                for v in (q15,q16)]
    assert metric_residuals(NUM)==[0,0]
    previous=metric_residuals(old_num)
    assert previous==[5632,0]
    field=matter_bank(labels,np.einsum("...jp,j->...p",bank,NUM,optimize=False))

    reports={}
    for mode in ("identity","reverse","swap"):
        rot=rotation(gamma,mode)
        at=verify_bracket(rot,d["clifford"],tr["translation_i_coefficients"])
        rep={"null_momentum":at,"post_hook_rows":[]}
        for row in rows:
            cov=pullback(row,rot)
            lower,top,den,bound=evaluate(cov,field)
            info={"degree":row["degree"],"exact_radical_degree15_nonzero_cells":int(np.any(lower,axis=-1).sum()),
                  "exact_radical_degree16_nonzero_cells_grade29_only":int(np.any(top,axis=-1).sum()),
                  "signed_bound":bound}
            if info["exact_radical_degree15_nonzero_cells"]:
                r,m=np.argwhere(np.any(lower,axis=-1))[0]
                a1,b=map(int,lower[r,m])
                # The source coefficient multiplies these integer outputs by
                # 2i/(DEN*scale*den), after the universal sqrt(i) cancels.
                info["lower_witness"]={"omitted_radical_raw_label":int(r)+16,"Fock_state":int(m),
                    "literal_coefficient":[str(Q(-2*b,DEN*scale*den)),str(Q(2*a1,DEN*scale*den))]}
            if row["degree"]==5:
                info["curvature_invisible_source"] = invisible_canary(gamma,d["clifford"]["C_inverse_columns"],d["geometry"],cov,wire)
            rep["post_hook_rows"].append(info)
        reports[mode]=rep
    assert any(x["post_hook_rows"][1]["curvature_invisible_source"] for x in reports.values())
    assert any(x["post_hook_rows"][1]["exact_radical_degree15_nonzero_cells"] for x in reports.values())
    out={"schema":"11d-frozen-normalized-physical-post-hook-bridge-test-v2",
         "input_sha256":{"highest_rows":sha(rf),"strict_full_lift":sha(ff),
                         "normalized_trial":sha(tf),"old_normalized_trial":sha(old),
                         "translation":sha(gf),"strict_A3_plan":sha(af),
                         **{k:sha(v) for k,v in fs.items()}},
         "previous_candidate_metric_class_residual_cells":previous,
         "rotations":reports,
         "scope":"Exact original routed highest row after two-spinor transport. A curvature-invisible null source changes the row. The unique invariant normalized matter lift in radical degrees 15 and 16 has nonzero degree-15 hook response. No claim about the full 77-column ansatz's source image, lower source radical degrees, or other extractions."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(reports))


if __name__=="__main__":
    main()
