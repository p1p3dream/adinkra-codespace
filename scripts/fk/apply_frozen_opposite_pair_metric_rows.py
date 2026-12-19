#!/usr/bin/env python3
"""Pull back the separating divided metric rows through the literal frozen map."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_frozen_pair_fourform_canary import field_matmul, residues
from check_frozen_pair_metric_residual import FIELDS, METRIC_PIN, MOM, setup
from evaluate_frozen_Maxwell_top_metric import SYM, wedge_sign
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import action_basis
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def row_selections(sector, fixture, readout):
    _, _, _, _, _, V, _ = action_basis(fixture)
    Vd = V.conj().T / np.sum(np.abs(V)**2, axis=0).round()[:, None]
    # The literal h has lowered indices, unlike the external Cartan labels.
    Vd *= np.array([-1]+[1]*10)[None,:]
    assert np.array_equal(Vd @ MOM, np.eye(11)[:,1])
    rows = []
    for r, bands in sorted(readout["sections"][sector]["bands"].items(), key=lambda z: int(z[0])):
        for block, packet in sorted(bands.items()):
            if not block.startswith("metric_"):
                continue
            for z in packet["literal_separating_rows"]:
                m = z["PBW_Weyl_mask"]
                a,b = z["external_Cartan_label"]
                assert 1 not in (a,b) and m.bit_count() == int(r)
                rows.append((m,a,b))
    assert len(rows) == (68 if sector == "Einstein" else 176)
    # Quotient by the p leg. Evaluate each Cartesian symmetric component in
    # the Cartan quotient. Independently verify these linear forms kill every
    # actual gradient, rather than assuming a preferred metric representative.
    Z = np.array([[Vd[a,i]*Vd[b,j]+(Vd[a,j]*Vd[b,i] if i!=j else 0)
                   for i,j in SYM] for _,a,b in rows], dtype=np.complex128)
    gradients=np.array([[MOM[i]*(j==a)+MOM[j]*(i==a) for i,j in SYM] for a in range(11)])
    assert not np.any(Z @ gradients.T)
    return rows, Z


def source_bands(sector, inputs, device_inputs=()):
    packets=[]
    exponents=set()
    for s in inputs:
        raw=(s/"manifest.json").read_bytes()
        z=json.loads(raw)
        assert z["schema"] == "11d-frozen-opposite-pair-highest-coefficient-source-v1"
        assert z["sector"] == sector and z["exponent"] in (1,2) and z["passive_lowest_weight_slot"] == 16
        exponents.add(z["exponent"])
        for k, band in z["bands"].items():
            assert all(a["exact_rank_from_characteristic_zero_ceiling"] for a in band["fields"].values())
            labels_raw=(s/f"g{k}.labels.json").read_bytes()
            labels=json.loads(labels_raw)["word_frame_addresses"]
            assert band["matrix_sha256"] == sha256((s/f"g{k}.coo").read_bytes()).hexdigest()
            assert len(labels) == band["columns"] and all(m.bit_count() == int(k) for m,h in labels)
            packets.append((int(k),z["carrier"],labels,band["fields"],band["polynomial_dimension"],
                            sha256(raw).hexdigest(),sha256(labels_raw).hexdigest()))
    for s, dev in device_inputs:
        plan_raw=(dev/"plan.json").read_bytes()
        plan=json.loads(plan_raw)
        v=json.loads((dev/"verified.json").read_bytes())
        raw=(s/"manifest.json").read_bytes()
        z=json.loads(raw)
        r,k=plan["grade"],plan["carrier"]
        assert v["plan_sha256"]==sha256(plan_raw).hexdigest()
        assert sha256(raw).hexdigest()==plan["source_stage_sha256"]
        assert z["sector"]==sector and plan["sector"]==sector and z["carrier"]==k and z["exponent"] in (1,2)
        exponents.add(z["exponent"])
        band=z["bands"][str(r)]
        p,n=plan["prime"],band["polynomial_dimension"]
        assert v["polynomial_rank"]==plan["polynomial_dimension"]==n
        assert v["rank_matches_independent_characteristic_zero_ceiling"]
        labels_raw=(s/f"g{r}.labels.json").read_bytes()
        assert sha256(labels_raw).hexdigest()==plan["source_labels_sha256"]
        labels=json.loads(labels_raw)["word_frame_addresses"]
        assert plan["rows"]==len(labels)==band["columns"]
        buf=(dev/"polynomial.bin").read_bytes()
        assert sha256(buf).hexdigest()==v["polynomial_frame_sha256"]
        bank=np.frombuffer(buf,dtype="<u2").reshape(len(labels),n)
        assert int(bank.max())<p
        # Bind the actual GPU basis, not only the carrier-coordinate layout.
        origin=sha256(labels_raw)
        origin.update(buf)
        packets.append((r,k,labels,{str(p):{"dense":bank}},n,
                        sha256(raw).hexdigest(),origin.hexdigest()))
    packets.sort(key=lambda q:(q[0],q[1]))
    assert len(exponents)==1
    assert len({q[:2] for q in packets}) == len(packets)
    return packets


def apply_row(row, field, n, p):
    if "dense" in field:
        if not row:
            return ()
        j,v=zip(*row.items(),strict=True)
        assert len(j)*(p-1)**2<2**63
        y=np.asarray([t%p for t in v],dtype=np.int64) @ field["dense"][list(j),:]
        return tuple((int(i),int(y[i]%p)) for i in np.flatnonzero(y%p))
    cols=field["kernel_sparse_columns"]
    assert len(cols)==n
    y=[sum(x*row.get(j,0) for j,x in c)%p for c in cols]
    return tuple((i,v) for i,v in enumerate(y) if v)


def run(clifford, metric, readout, sector, inputs, out, device_inputs=()):
    c, m, t = [k.read_bytes() for k in (clifford,metric,readout)]
    assert sha256(c).hexdigest() == GAMMA_PIN and sha256(m).hexdigest() == METRIC_PIN
    cl = json.loads(c)
    rows,Z = row_selections(sector,cl,json.loads(t))
    W,C,A,B,chart,den = setup(cl,json.loads(m))
    chart_lookup={ij:k for k,ij in enumerate(SYM)}
    keep=[chart_lookup[ij] for ij in chart]
    scale = np.array([2 if aa==bb==0 else -2 if aa==bb else 0 for aa,bb in SYM], dtype=np.int64)
    exact_scale = Z @ scale
    columns=source_bands(sector,inputs,device_inputs)
    src_ids=[(r,k) for r,k,*_ in columns]
    band_rows=Counter(x.bit_count() for x,*_ in rows)
    caps={str(r): min(n,sum(d for g,k,_,_,d,*_ in columns
                            if (k=="H" and abs(r-g)==1) or (k=="scale" and r==g)))
          for r,n in sorted(band_rows.items())}
    out.mkdir(exist_ok=False,parents=True)
    results={}
    for p, imag in FIELDS.items():
        if any(str(p) not in c[3] for c in columns):
            continue
        assert den%p
        z = residues(Z[:,keep],p,imag)
        w, cc = [field_matmul(residues(x,p,imag).reshape(-1,55),z.T.copy(),p)
                 .reshape(32,320,len(rows)) for x in (W,C)]
        sc = residues(exact_scale*den,p,imag)
        raw_rows=[{} for _ in rows]
        offset=0
        for grade, carrier, labels, fields, n, _, _ in columns:
            coords = {tuple(q):i for i,q in enumerate(labels)}
            # Each row queries at most 32 PBW predecessors, not every source
            # word. The source index is shared across all separating rows.
            direct = [[] for _ in rows]
            for row_id,(word,a,b) in enumerate(rows):
                if carrier == "scale":
                    j=coords.get((word,0))
                    if j is not None and sc[row_id]:
                        direct[row_id].append((j,int(sc[row_id])))
                    continue
                if abs(word.bit_count()-grade) != 1:
                    continue
                use = w if word.bit_count() == grade+1 else cc
                for d in range(32):
                    if bool(word&(1<<d)) != (use is w):
                        continue
                    x = word^(1<<d)
                    sign = wedge_sign(d,x)
                    for h in np.flatnonzero(use[d,:,row_id]):
                        j=coords.get((x,int(h)))
                        if j is not None:
                            direct[row_id].append((j,sign*int(use[d,h,row_id])))
            for i,row in enumerate(direct):
                raw_rows[i].update((offset+j,v) for j,v in apply_row(dict(row),fields[str(p)],n,p))
            offset+=n
        rank=solve(raw_rows,offset,p)
        rj=json.dumps(raw_rows,separators=(",",":")).encode()+b"\n"
        (out/f"rows-{p}.json").write_bytes(rj)
        results[str(p)] = {"columns":offset,"rank":rank["rank"],
                           "matrix_sha256":sha256(rj).hexdigest(),
                           "rank_by_PBW_grade":{str(r):solve([row for row,(x,*_) in
                               zip(raw_rows,rows,strict=True) if x.bit_count()==r],offset,p)["rank"]
                               for r in sorted({x.bit_count() for x,*_ in rows})}}
        assert rank["rank"] <= sum(caps.values())
        print(sector,p,offset,len(rows),rank["rank"],flush=True)
    assert results
    (out/"receipt.json").write_text(json.dumps({
        "schema":"11d-frozen-opposite-pair-literal-metric-separating-rows-v1",
        "sector":sector,"readout_sha256":sha256(t).hexdigest(),"metric_plan_sha256":METRIC_PIN,
        "gradient_annihilator_exact":True,"row_labels":rows,"source_bands":src_ids,
        "source_hashes":[q[-2:] for q in columns],"common_metric_row_scale":den,
        "metric_upper_bound_by_PBW_grade":caps,"fields":results,
        "partial_source_metric_rank_over_Qi":sum(caps.values()) if
             any(x["rank"]==sum(caps.values()) for x in results.values()) else None,
        "fourform_and_rarita_included":False,
        "full_source_membership_claim":False},indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","metric","readout","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--sector",choices=("Einstein","Rarita"),required=True)
    p.add_argument("--input",type=Path,action="append",default=[])
    p.add_argument("--gpu-input",type=Path,nargs=2,action="append",default=[])
    a=p.parse_args()
    assert a.input or a.gpu_input
    run(a.clifford,a.metric,a.readout,a.sector,a.input,a.out,a.gpu_input)
