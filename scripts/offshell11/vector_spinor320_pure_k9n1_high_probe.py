#!/usr/bin/env python3
"""Exact s0 pure01001 transfer from all six strict K9,N1 channels."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_strict_source_longitudinal_v1 as long
import vector_spinor320_cubic_null_scalar_gate as cubic

SOURCE=ROOT/"results/direct_splitting_vector_spinor320_k9n1_20261031/source-fock.json"
SOURCE_SHA="341870f12fe38e4a8a14a9265ca0c1f49a7b3d4bb263eb8393ad86716ca43ee6"
COUPLINGS=ROOT/"results/direct_splitting_vector_spinor320_six_k9_20261031/couplings.json"
COUPLINGS_SHA="600c594e34dbc2c634d4fccce196bde757fd9bbb8a9a95dc8aa29f4de30f2d76"
OUT=ROOT/"results/direct_splitting_vector_spinor320_pure_k9n1_high_20261031/receipt.json"


def integer_pair(z:complex)->tuple[int,int]:
    value=(int(round(z.real)),int(round(z.imag)))
    if complex(*value)!=z:raise AssertionError("non-Gaussian integer")
    return value


def k9_sources(inverse,dual_column=7):
    columns=json.loads(SOURCE.read_text())["columns"]
    result=[]
    for col in columns:
        out={}
        for physical,charge,re,im in col:
            step,radical=cd.prime_act(charge,dual_column)
            if not step:continue
            for fock,active in inverse[128+physical].items():
                if fock.bit_count()%2!=1:raise AssertionError("physical128 Fock parity")
                key=fock,radical
                value=raw.zmul((re,im),active)
                out[key]=raw.zadd(out.get(key,(0,0)),(step*value[0],step*value[1]))
        result.append({k:v for k,v in out.items() if v!=(0,0)})
    if len(result)!=9 or any(not x for x in result):
        raise AssertionError("K9,N1 Fock support")
    return result


def k9_source_terms(inverse):
    columns=json.loads(SOURCE.read_text())["columns"]
    result=[]
    for col in columns:
        items=[]
        for physical,charge,re,im in col:
            for fock,active in inverse[128+physical].items():
                if fock.bit_count()%2!=1:
                    raise AssertionError("physical128 Fock parity")
                value=raw.zmul((re,im),active)
                if value!=(0,0):items.append((fock,charge,value))
        result.append(items)
    return result


def coefficient_cache(g,h,lower,c,transverse,used,momentum):
    triples=np.array(list(itertools.combinations(range(32),3)),dtype=np.int64)
    ix,jx,kx=(triples[:,z] for z in range(3))
    basis=[g[1],g[6],*transverse]
    gamma3={(a,ci):c@cubic.wedge3(basis[a],momentum,lower[ci])
            for a in set(x[0] for x in used) for ci in range(11)}
    result={}
    for a,spin in used:
        total=np.zeros(len(triples),dtype=np.complex128)
        for ci in range(11):
            mat=gamma3[a,ci]
            b=(c@h[ci])[:,spin]
            total+=mat[ix,jx]*b[kx]+mat[jx,kx]*b[ix]-mat[ix,kx]*b[jx]
        result[a,spin]=total
    return triples,result


def operator_for_channel(coupling,triples,cache,c,t):
    forms=np.zeros((9,len(triples)),dtype=np.complex128)
    for alpha,i,vector,spin,re,im in coupling:
        if alpha==0:forms[i]+=(re+1j*im)*cache[vector,spin]
    exterior={}
    for i in range(9):
        for index in np.nonzero(forms[i])[0]:
            mask=sum(1<<int(x) for x in triples[index])
            exterior[0,i,mask]=integer_pair(forms[i,index])
    # The scalar anchor deliberately had a nonzero factorizing component;
    # a general high channel may already be primitive. The latter case is
    # legitimately projected by multiplication by 15.
    contraction=0
    for (_,_,mask),value in exterior.items():
        a,b,d=[j for j in range(32) if mask&(1<<j)]
        contraction+=int(c[a,b]!=0 or c[a,d]!=0 or c[b,d]!=0)
    if contraction:
        projected,_=cubic.primitive_01001_projection(exterior,c)
    else:
        projected={key:cubic.zscale(value,15) for key,value in exterior.items()}
    pbw=cubic.pbw_reduce(projected,t)
    by_i=[[] for _ in range(9)]
    for (order,i,word),value in pbw.items():
        if order or (word&0xffff).bit_count()!=1:continue
        by_i[i].append(((word&0xffff).bit_length()-1,word>>16,value))
    return by_i,len(exterior),len(projected),len(pbw),contraction


def full_series_parity(coupling,triples,caches,c,t):
    exterior={}
    for order,cache in enumerate(caches):
        forms=np.zeros((9,len(triples)),dtype=np.complex128)
        for alpha,i,vector,spin,re,im in coupling:
            if alpha==0:forms[i]+=(re+1j*im)*cache[vector,spin]
        for i in range(9):
            for index in np.nonzero(forms[i])[0]:
                mask=sum(1<<int(x) for x in triples[index])
                exterior[order,i,mask]=integer_pair(forms[i,index])
    pure,_=cubic.primitive_01001_projection(exterior,c)
    pbw=cubic.pbw_reduce(pure,t)
    counts={}
    for (order,_,word),value in pbw.items():
        degree=(word&0xffff).bit_count()
        counts[order,degree]=counts.get((order,degree),0)+1
        if degree%2!=1:
            raise AssertionError("odd radical parity lost in full cubic series")
    return {f"s{order}_r{degree}":count for (order,degree),count in sorted(counts.items())}


def action(operator,sources,dual_column):
    out={}
    for i in range(9):
        for gamma,active_mask,value in operator[i]:
            for state,a,source in sources[i]:
                step,target=cd.active_word(active_mask,state)
                if not step:continue
                z=raw.zmul(value,source)
                for radical,factor in raw.radial_w2(gamma,a,dual_column).items():
                    if not 0<=radical<256:
                        raise AssertionError("radical Fock state exceeds 8 bits")
                    key=(target<<8)|radical
                    out[key]=raw.zadd(out.get(key,(0,0)),
                                      (step*factor*z[0],step*factor*z[1]))
    return {k:v for k,v in out.items() if v!=(0,0)}


def main():
    for path,sha in ((SOURCE,SOURCE_SHA),(COUPLINGS,COUPLINGS_SHA),
                     (cd.GAMMA,cd.GAMMA_SHA),(cd.SCREEN,cd.SCREEN_SHA),
                     (cd.JOIN,cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise AssertionError(f"input drift {path}")
    t=cd.charge_dual()
    radial_canary=0
    for gamma in range(16):
        for a in range(16):
            for column in range(16):
                one,state=cd.prime_act(a,column)
                two,target=cd.prime_act(gamma,state)
                direct={}
                if one*two:direct[target]=one*two
                pairing=cd.radial_b(gamma,a)
                if pairing:direct[column]=direct.get(column,0)-pairing
                direct={k:v for k,v in direct.items() if v}
                if direct!=raw.radial_w2(gamma,a,column):
                    raise AssertionError("radical W2 product canary")
                radial_canary+=1
    _,inverse=cd.read_join()
    sources=k9_sources(inverse)
    source_terms=k9_source_terms(inverse)
    couplings=json.loads(COUPLINGS.read_text())["columns"]
    used={(vector,spin) for coupling in couplings for alpha,i,vector,spin,re,im in coupling
          if alpha==0}
    g,h,lower,c,transverse=cubic.frame()
    triples,cache=coefficient_cache(g,h,lower,c,transverse,used,g[1])
    triples1,cache1=coefficient_cache(g,h,lower,c,transverse,used,g[6])
    if not np.array_equal(triples,triples1):
        raise AssertionError("momentum series triple order")
    full_parity={str(channel):full_series_parity(couplings[channel],triples,
                                                  (cache,cache1),c,t)
                 for channel in (4,5)}
    projected=[];details=[];operators={}
    for channel,coupling in enumerate(couplings):
        operator,exterior_n,pure_n,pbw_n,contraction=operator_for_channel(
            coupling,triples,cache,c,t)
        if channel in (4,5):operators[channel]=operator
        y=action(operator,source_terms,7)
        p6=high.project6(y) if y else {}
        projected.append(p6)
        details.append({"channel":channel,"exterior_terms":exterior_n,
                        "pure_exterior_terms":pure_n,"pbw_terms":pbw_n,
                        "operator_N1_terms":sum(len(x) for x in operator),
                        "factorizing_contraction_terms":contraction,
                        "output_N2_support":len(y),"P6_support":len(p6)})
        print(json.dumps(details[-1]),flush=True)
    # Independent auxiliary-Fock-column control. It need not itself carry
    # rank two, but a nonzero transfer must be reproduced away from column7.
    second_column=None
    second=[]
    for column in range(16):
        if column==7:continue
        trial=[high.project6(action(operators[channel],source_terms,column))
               for channel in (4,5)]
        if any(trial):
            second_column,second=column,trial
            break
    if second_column is None:
        raise AssertionError("no second dual-column high control")
    mutation=False
    for i in range(9):
        if not operators[4][i] or not source_terms[i]:continue
        for index in range(min(8,len(source_terms[i]))):
            altered=[x.copy() for x in source_terms]
            fock,a,coefficient=altered[i][index]
            altered[i][index]=(fock,a,raw.zadd(coefficient,(1,0)))
            if high.project6(action(operators[4],altered,7))!=projected[4]:
                mutation=True
                break
        if mutation:break
    if not mutation:
        raise AssertionError("source-coefficient mutation undetected")
    rank2=None
    for i in range(6):
        for j in range(i+1,6):
            minor=long.first_rank_two([projected[i],projected[j]])
            if minor is not None:
                rank2={"channels":[i,j],"minor":minor}
                break
        if rank2:break
    report={"schema":"strict320-pure01001-K9N1-s0-high-probe-v1",
            "passed":True,"source_payload_sha256":SOURCE_SHA,
            "coupling_payload_sha256":COUPLINGS_SHA,
            "source_Fock_support":[len(x) for x in sources],
            "source_physical_D_term_support":[len(x) for x in source_terms],
            "radical_W2_product_canary_checks":radial_canary,
            "second_dual_column":second_column,
            "second_dual_column_P6_support":[len(x) for x in second],
            "source_coefficient_mutation_detected":mutation,
            "complete_s_series_radical_parity":full_parity,
            "used_external_vector_spinor_cells":len(used),
            "channels":details,"P6_rank2_witness":rank2,
            "boundary":"Exact s0 transfer from the complete six 320 tensor K9,N1 channels at dual Fock column7. Not the full strict source: K1,N2 and higher-s corrections remain. No intrinsic image-head or physical-quotient claim."}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"passed":True,"rank2":rank2 is not None,
                      "receipt":str(OUT.relative_to(ROOT))}))


if __name__=="__main__":main()
