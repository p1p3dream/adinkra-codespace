#!/usr/bin/env python3
"""Find exact per-source-gauge-channel rank certificates from the raw X5 archive."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from certify_physical_x5_joint_block_minor import (
    PLAN_ROWS,PRIMES,READOUT,determinant,digest,sparse_matrix,
)
from verify_physical_x5_full_joint_raw_minor import collect
from verify_physical_x5_quartic_stream import read as read_quartic, same_inputs, ROWS as QUARTIC_ROWS
from verify_physical_x5_refinement_pilot import (
    PROFILES as REFINEMENT_PROFILES, PRIMES as REFINEMENT_PRIMES,
    BANDS as REFINEMENT_BANDS, match_lane, read_profile,
)


def elimination(orig,p,make_kernel=True):
    """Modular RREF, tracking original pivot rows and checking its kernel."""
    assert p%4==3
    keep=np.flatnonzero(np.any(orig,axis=(1,2)))
    a=orig[keep].copy()
    piv=[]
    row=0
    n=a.shape[1]
    for c in range(n):
        at=np.flatnonzero(np.any(a[row:,c],axis=1))
        if not len(at):
            continue
        i=row+int(at[0])
        a[[row,i]]=a[[i,row]]
        keep[[row,i]]=keep[[i,row]]
        r,i=map(int,a[row,c])
        s=pow((r*r+i*i)%p,-1,p)
        r,i=r*s%p,-i*s%p
        x,y=a[row,c:].T.copy()
        a[row,c:,0]=(r*x-i*y)%p
        a[row,c:,1]=(r*y+i*x)%p
        x,y=a[row,c:].T.copy()
        ids=np.flatnonzero(np.any(a[:,c],axis=1))
        ids=ids[ids!=row]
        u,v=a[ids,c].T.copy()
        u,v=u[:,None],v[:,None]
        a[ids,c:,0]=(a[ids,c:,0]-u*x+v*y)%p
        a[ids,c:,1]=(a[ids,c:,1]-u*y-v*x)%p
        piv.append(c)
        row+=1
    free=sorted(set(range(n))-set(piv))
    K=np.zeros((n,len(free),2),dtype=np.int64)
    if make_kernel:
        if free and piv:
            K[piv]=(-a[:len(piv),free])%p
        K[free,np.arange(len(free)),0]=1
        assert not product(orig,K,p).any()
    return piv,keep[:len(piv)],K


def product(a,b,p):
    assert a.shape[1]==b.shape[0]
    n=a.shape[0]
    out=np.zeros((n,b.shape[1],2),dtype=np.int64)
    for j in range(a.shape[1]):
        ids=np.flatnonzero(np.any(b[j],axis=1))
        if not len(ids):
            continue
        x,y=a[:,j].T
        u,v=b[j,ids].T
        out[:,ids,0]=(out[:,ids,0]+x[:,None]*u-y[:,None]*v)%p
        out[:,ids,1]=(out[:,ids,1]+x[:,None]*v+y[:,None]*u)%p
    return out


def chosen_rows(kind,ds):
    count=QUARTIC_ROWS if kind=="quartic" else PLAN_ROWS[kind]
    assert count%6==0
    per=count//6
    return np.concatenate([np.arange(d*per,(d+1)*per) for d in ds])


def restricted_rows(kind, ds, vector_zero_momenta):
    if vector_zero_momenta is None or 1 not in ds:
        return chosen_rows(kind,ds)
    # The physical monomial is a separate contiguous block before the
    # exterior row hash. Setting coordinates to zero kills entire blocks
    # and cannot mix different exterior hash assignments.
    degree, block, monomial_count = {
        "leading": (2,64,66), "cubic": (3,64,286), "quartic": (4,32,1001)
    }[kind]
    monomials=list(combinations_with_replacement(range(11),degree))
    assert len(monomials)==monomial_count
    return np.concatenate([
        np.arange((source*monomial_count+k)*block,(source*monomial_count+k+1)*block)
        for source in ds for k,m in enumerate(monomials)
        if source!=1 or set(m).isdisjoint(vector_zero_momenta)
    ])


def read_columns(kind,groups,data,cols,p):
    q=PLAN_ROWS[kind]
    ret=np.stack([np.frombuffer(data[kind,groups[c]][p,c],dtype="<u4").reshape(q,2)
                  for c in cols],axis=1).astype(np.int64)
    assert (ret<p).all()
    return ret


def certificate(orig,rows,cols,p):
    mat=[[tuple(map(int,orig[r,c])) for c in cols] for r in rows]
    det=determinant(mat,p)
    assert not cols or any(det)
    return list(det),sparse_matrix(mat)


def case(leading,cubic,p,present,ds,vector_zero_momenta=None):
    ld=restricted_rows("leading",ds,vector_zero_momenta)
    cd=restricted_rows("cubic",ds,vector_zero_momenta)
    L=leading[ld]
    C=cubic[cd]
    lp,lrows,K=elimination(L,p)
    ldet,lmat=certificate(L,lrows,lp,p)
    if len(present)==77:
        small=K
    else:
        _,_,small=elimination(L[:,present],p)
    residual=product(C,small,p)
    rp,rr,Kc=elimination(residual,p)
    rdet,rmat=certificate(residual,rr,rp,p)
    free=sorted(set(range(77))-set(lp))
    # Store the projected cubic basis by original coefficient columns.
    vec=[[[present[j],int(a),int(b)] for j,(a,b) in enumerate(small[:,k]) if a or b]
         for k in rp]
    support=[int(j) for j in np.flatnonzero(np.any(K,axis=(1,2)))]
    full_support=set(support)<=set(present)
    joint_kernel=None
    joint_support=None
    if full_support:
        # With subset coverage, all leading-null vectors are supported on
        # available cubic columns. Recover the actual modular joint kernel,
        # not the nullspace of a matrix with unavailable entries zero-filled.
        reduced=product(small,Kc,p)
        assert reduced.shape[1]==77-len(lp)-len(rp)
        assert not product(L[:,present],reduced,p).any()
        assert not product(C,reduced,p).any()
        joint_kernel=[[[present[j],int(a),int(b)] for j,(a,b) in enumerate(v) if a or b]
                      for v in reduced.transpose(1,0,2)]
        joint_support=sorted({j for v in joint_kernel for j,_,_ in v})
    elif len(lp)+len(rp)==77:
        joint_kernel,joint_support=[],[]
    return {
        "gauge_source_degrees":list(ds),
        "vector_zero_momenta":vector_zero_momenta,
        "leading_rows_checked":len(ld),"leading_modular_rank":len(lp),
        "leading_minor_rows":ld[lrows].tolist(),"leading_minor_columns":lp,
        "leading_minor_det":ldet,"leading_minor_entries":lmat,
        "leading_modular_free_columns":free,
        "all_leading_kernel_support":support,
        "missing_cubic_columns_on_leading_kernel":sorted(set(support)-set(present)),
        "restricted_cubic_residual_rank":len(rp),
        "leading_kernel_dimension_supported_on_available_cubic_columns":small.shape[1],
        "cubic_kernel_dimension_supported_on_available_cubic_columns":small.shape[1]-len(rp),
        "cubic_minor_rows":cd[rr].tolist(),
        "cubic_minor_entries":rmat,"cubic_minor_det":rdet,"cubic_projected_input_vectors":vec,
        "joint_rank_lower_bound":len(lp)+len(rp),
        "joint_rank_exhausted_in_this_prime":full_support or len(lp)+len(rp)==77,
        "certified_complete_modular_joint_kernel":joint_kernel,
        "dressed_and_quartic_needed_columns":joint_support,
    }


def quartic_case(out,L,C,Q,p,cubic_present,quartic_present):
    """Add quartic rank only on inputs whose entire L and C response is known."""
    assert C.shape[1]==len(cubic_present) and Q.shape[1]==len(quartic_present)
    ds=out["gauge_source_degrees"]
    zeros=out["vector_zero_momenta"]
    cd=restricted_rows("cubic",ds,zeros)
    qd=restricted_rows("quartic",ds,zeros)
    common=sorted(set(cubic_present)&set(quartic_present))
    cslots=[cubic_present.index(c) for c in common]
    qslots=[quartic_present.index(c) for c in common]
    _,_,K=elimination(L[restricted_rows("leading",ds,zeros)][:,common],p)
    cubic_on_K=product(C[cd][:,cslots],K,p)
    _,_,Kc=elimination(cubic_on_K,p)
    V=product(K,Kc,p)
    # V is an exact modular joint-kernel on the common, completely
    # observed input columns, regardless of values in the other columns.
    assert not product(C[cd][:,cslots],V,p).any()
    residual=product(Q[qd][:,qslots],V,p)
    piv,rr,_=elimination(residual,p)
    det,mat=certificate(residual,rr,piv,p)
    vec=[[[common[j],int(a),int(b)] for j,(a,b) in enumerate(V[:,k]) if a or b] for k in piv]
    rank=out["joint_rank_lower_bound"]+len(piv)
    assert rank<=77
    out.update(
        common_cubic_quartic_input_columns=common,
        quartic_rank_on_authenticated_joint_l_c_kernel=len(piv),
        quartic_minor_rows=qd[rr].tolist(),quartic_minor_det=det,quartic_minor_entries=mat,
        quartic_projected_input_vectors=vec,
        three_band_joint_rank_lower_bound=rank)


def load_quartic(paths,pilot,root,groups):
    if not paths:
        assert pilot is None
        return {},None
    assert pilot is not None
    receipt=json.loads(pilot.read_bytes())
    assert receipt["schema"]=="11d-physical-x5-resident-quartic-cuda-pilot-v1"
    assert receipt["readout_sha256"]==READOUT
    selection=json.loads((root/"selection.json").read_bytes())["leading"]
    leading={e["group"]:root/e["path"] for e in selection}
    quarters={}
    for path in paths:
        m,v=read_quartic(path)
        assert m["plan_sha256"]==receipt["plan_sha256"]
        assert m["word_start"]==0 and m["word_end_exclusive"]==m["word_count_total"]
        j=m["group"]
        orig=json.loads(leading[j].read_bytes())
        same_inputs(m,orig,("ordinals","source_group_sha256","source_pbw_plan_sha256",
            "raw_terms_by_lane","source_sha256_by_lane","word_count_total"))
        for i,c in enumerate(m["ordinals"]):
            assert groups[c]==j
            if c in quarters:
                assert np.array_equal(quarters[c],v[:,i])
            else:
                quarters[c]=v[:,i]
    return quarters,digest(pilot.read_bytes())


def load_refinement(paths,pilot,root,groups,base_overrides=None):
    if not paths:
        assert pilot is None
        return {},None,[]
    assert pilot is not None
    sealed=json.loads(pilot.read_bytes())
    assert sealed["schema"]=="11d-physical-x5-lowest-gauge-fused-refinement-pilot-v1"
    assert sealed["readout_sha256"]==READOUT
    selection=json.loads((root/"selection.json").read_bytes())["leading"]
    leading={e["group"]:(root/e["path"],e) for e in selection}
    if base_overrides:
        leading.update({g:(Path(e["path"]),e) for g,e in base_overrides.items()})
    profiles={}
    artifacts=[]
    for path in paths:
        band=path.parent.name
        profile=path.parent.parent.name
        assert band in REFINEMENT_PROFILES[profile]
        meta,values=read_profile(path,profile,band)
        assert meta["plan_sha256"]==sealed["plans"][profile][band]["plan_sha256"]
        assert meta["word_start"]==0 and meta["word_end_exclusive"]==meta["word_count_total"]
        group=meta["group"]
        base,stamp=leading[group]
        blob=base.read_bytes()
        assert digest(blob)==stamp["report_sha256"]
        orig=json.loads(blob)
        assert meta["frozen_group_ordinals"]==orig["ordinals"]
        ords=meta["ordinals"]
        assert ords and ords==[c for c in orig["ordinals"] if c in ords]
        if ords==orig["ordinals"]:
            assert meta["source_group_sha256"]==orig["source_group_sha256"]
        store=profiles.setdefault((profile,band),{})
        for c in ords:
            assert groups[c]==group
            _,i=match_lane(orig,meta,c)
            if c in store:
                assert np.array_equal(store[c],values[:,i])
            else:
                store[c]=values[:,i]
        artifacts.append([profile,band,group,str(path),digest(path.read_bytes()),meta["rows_sha256"]])
    return profiles,digest(pilot.read_bytes()),artifacts


def refinement_case(out,L,C,p,cubic_present,profiles):
    """Restrict all seven new bands to one authenticated joint kernel."""
    assert (out["gauge_source_degrees"],out["vector_zero_momenta"]) in (
        ([2,5],None),([1,2,5],[0,1]))
    order=[(profile,band)
           for profile,bands in REFINEMENT_PROFILES.items() for band in bands]
    if not all(key in profiles for key in order):
        return
    common=sorted(set(cubic_present).intersection(*(profiles[key] for key in order)))
    cslots=[cubic_present.index(c) for c in common]
    ds=out["gauge_source_degrees"]
    zeros=out["vector_zero_momenta"]
    l=L[restricted_rows("leading",ds,zeros)][:,common]
    c=C[restricted_rows("cubic",ds,zeros)][:,cslots]
    _,_,K=elimination(l,p)
    _,_,Kc=elimination(product(c,K,p),p)
    V=product(K,Kc,p)
    assert not product(l,V,p).any() and not product(c,V,p).any()
    projected=[]
    row_ids=[]
    field=REFINEMENT_PRIMES.index(p)
    if V.shape[1]:
        for profile,band in order:
            if profile=="lowest-transverse-Koszul":
                rows=np.arange(REFINEMENT_BANDS[band][1])
            elif profile=="lowest-scalar-forms":
                rows=chosen_rows(band,(2,5))
            else:
                rows=restricted_rows(band,ds,zeros)
            block=np.stack([profiles[profile,band][i][field,rows] for i in common],
                           axis=1).astype(np.int64)
            projected.append(product(block,V,p))
            row_ids.extend((profile,band,int(x)) for x in rows)
    residue=np.concatenate(projected,axis=0) if projected else np.zeros((0,0,2),np.int64)
    piv,rr,Kext=elimination(residue,p)
    rdet,rmat=certificate(residue,rr,piv,p)
    vec=[[[common[j],int(a),int(b)] for j,(a,b) in enumerate(V[:,k]) if a or b] for k in piv]
    rank=out["joint_rank_lower_bound"]+len(piv)
    assert rank<=77
    base=out["dressed_and_quartic_needed_columns"]
    complete=base is not None and set(base)<=set(common)
    refined=None
    if complete:
        assert V.shape[1]==77-out["joint_rank_lower_bound"]
        assert residue.shape[1]==V.shape[1]
        result=product(V,Kext,p)
        refined=[[[common[j],int(a),int(b)] for j,(a,b) in enumerate(w) if a or b]
                 for w in result.transpose(1,0,2)]
    elif rank==77:
        refined=[]
    out.update(refinement_covered_common_columns=common, refinement_rank_increment=len(piv),
               refinement_minor_rows=[row_ids[i] for i in rr], refinement_minor_entries=rmat,
               refinement_minor_det=rdet,refinement_projected_input_vectors=vec,
               joint_rank_with_fused_lowest_refinement_lower_bound=rank,
               complete_modular_kernel_after_refinement=refined)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--extra-cubic",type=Path,nargs="*",default=[])
    ap.add_argument("--vector-priority",action="store_true",
                    help="Only report G1 and the joint G1/G2 restriction.")
    ap.add_argument("--scalar-preserving",action="store_true",
                    help="Also report the joint G2/G5 restriction that preserves D.Psi.")
    ap.add_argument("--scalar-focus",action="store_true",
                    help="Only report the free and combined scalar-preserving tests.")
    ap.add_argument("--transverse-scalar",type=Path,
                    help="Add the necessary transverse G1 restriction using the pinned scalar-composition receipt.")
    ap.add_argument("--quartic-pilot",type=Path)
    ap.add_argument("--quartic",type=Path,nargs="*",default=[])
    ap.add_argument("--refinement-pilot",type=Path)
    ap.add_argument("--refinement",type=Path,nargs="*",default=[])
    a=ap.parse_args()
    root=a.archive.resolve()
    manifest=root/"p3-production-manifest.json"
    groups,data,shards=collect(root,json.loads(manifest.read_bytes()),
                               [p.resolve() for p in a.extra_cubic])
    present=sorted(c for c,g in groups.items() if ("cubic",g) in data)
    quarters,quartic_seal=load_quartic(a.quartic,a.quartic_pilot,root,groups)
    refined,refinement_seal,refinement_artifacts=load_refinement(a.refinement,
                                              a.refinement_pilot,root,groups)
    qp=sorted(quarters)
    assert not a.scalar_focus or a.transverse_scalar is not None
    allcases=([(2,5)] if a.scalar_focus else
              [(1,),(1,2)] if a.vector_priority else [(d,) for d in range(6)]+[(1,2),tuple(range(6))])
    if a.scalar_preserving and not a.scalar_focus:
        allcases.append((2,5))
    allcases=[(ds,None) for ds in allcases]
    scalar_seal=None
    if a.transverse_scalar:
        receipt=json.loads(a.transverse_scalar.read_bytes())
        assert receipt["schema"]=="11d-physical-x5-source-gauge-scalar-semiprepotential-v2"
        assert receipt["freely_parameterized_zero_scalar_gauge_degrees"]==[2,5]
        # Slot one of the production plan is the first Cartesian seed.
        # Its scalar variation is 32*(p0-p1), so it is a legitimate
        # transverse parameter on this subspace. On that subspace the
        # seed is in the localized Koszul image wherever p != 0.
        vector_seed=receipt["vector_scalar_response_matrix"][0]
        assert vector_seed["axes"]==[0]
        assert vector_seed["momentum"]==[[32,1,0,1],[-32,1,0,1]]+[[0,1,0,1]]*9
        if not a.scalar_focus:
            allcases.append(((1,),[0,1]))
        allcases.append(((1,2,5),[0,1]))
        scalar_seal=digest(a.transverse_scalar.read_bytes())
    fields=[]
    for p in PRIMES:
        L=read_columns("leading",groups,data,list(range(77)),p)
        C=read_columns("cubic",groups,data,present,p)
        Q=None
        if qp:
            from verify_physical_x5_quartic_stream import PRIMES as QPRIMES
            i=QPRIMES.index(p)
            Q=np.stack([quarters[c][i] for c in qp],axis=1).astype(np.int64)
        out=[]
        for ds,zeros in allcases:
            q=case(L,C,p,present,ds,zeros)
            if Q is not None:
                quartic_case(q,L,C,Q,p,present,qp)
            if refined and (ds==(2,5) or (ds==(1,2,5) and zeros==[0,1])):
                refinement_case(q,L,C,p,present,refined)
            out.append(q)
            print({"prime":p,"degrees":ds,"vector_zero_momenta":zeros,"leading":q["leading_modular_rank"],
                   "joint_lower":q["joint_rank_lower_bound"],
                   "three_band_lower":q.get("three_band_joint_rank_lower_bound"),
                   "refinement_lower":q.get("joint_rank_with_fused_lowest_refinement_lower_bound"),
                   "missing":len(q["missing_cubic_columns_on_leading_kernel"])},flush=True)
        fields.append({"prime":p,"cases":out})
    out={"schema":"11d-physical-x5-source-gauge-degree-resolved-rank-v1",
         "readout_sha256":READOUT,"manifest_sha256":digest(manifest.read_bytes()),
         "selection_sha256":digest((root/"selection.json").read_bytes()),
         "checked_shards":[[k,g,*v] for (k,g),v in sorted(shards.items())],
         "source_columns":77,"archived_cubic_columns":present,"fields":fields,
         "authenticated_quartic_input_columns":qp,"quartic_pilot_sha256":quartic_seal,
         "scalar_gauge_composition_sha256":scalar_seal,
         "refinement_pilot_sha256":refinement_seal,
         "refinement_input_shards":refinement_artifacts,
         "quartic_input_shards":[[str(f),digest(f.read_bytes())] for f in a.quartic],
         "scope":"Authenticated post-X5 projected leading, cubic and any supplied quartic rows for the stated source spinor gauge channels. These channels are not the ordinary target gauge arrows."}
    a.output.write_text(json.dumps(out,separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
