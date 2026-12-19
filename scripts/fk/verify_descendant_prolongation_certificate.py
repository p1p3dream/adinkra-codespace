#!/usr/bin/env python3
"""Verify exact prolonged descendant certificates and compare the null Euler maps."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from solve_descendant_prolongations import (
    add, axpy, dense_minor_value, echelon, first_equations, kernel_maps,
    second_equations, shifts,
)


def decode(rows):
    return [{int(i): Q(n,d) for i,n,d in row} for row in rows]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_minor(rows, certificate, size):
    selected = certificate["rows"]
    columns = certificate["columns"]
    assert len(set(selected)) == len(set(columns)) == size
    m = dense_minor_value(rows, selected, columns, certificate["prime"])
    assert m and m == certificate["determinant"]
    return m


def check_first(data, cert):
    totals = {"literal_rows":0, "Dpsi_kernel_dimension":0, "allowed_A3_dimension":0}
    blocks = []
    for sigma, c in enumerate(cert):
        forms, rows = first_equations(data,sigma)
        assert c["A3"] == forms
        k = c["kernel_dimension"]
        free = c["free_D_psi_columns"]
        N, L = decode(c["N"]),decode(c["L"])
        A = decode(c["A3_map"]) if "A3_map" in c else [{j: Q(1)} for j in forms]
        a_free = c.get("A3_free",forms)
        assert len(free)==len(set(free))==k and all(0 <= j < 320 for j in free)
        assert len(N)==len(L)==320 and len(A)==len(forms)
        assert len(set(a_free))==len(a_free) and set(a_free)<=set(forms)
        for i,j in enumerate(free):
            assert N[j]=={i:Q(1)} and not L[j]
        for h,j in zip(forms,A):
            if h in a_free:
                assert j=={h:Q(1)}
        coordinates = [
            {**{i:x for i,x in u.items()},**{k+i:x for i,x in v.items()}}
            for u,v in zip(N,L)
        ] + [{k+i:x for i,x in v.items()} for v in A]
        for row in rows:
            residual={}
            for j,x in row.items():
                axpy(residual,coordinates[j],x)
            assert residual=={}
        check_minor(rows,c["pivot_minor"],320+len(forms)-k-len(a_free))
        totals["literal_rows"] += len(rows)
        totals["Dpsi_kernel_dimension"] += k
        totals["allowed_A3_dimension"] += len(a_free)
        blocks.append({"N":N,"L":L,"A3":forms,"A3_free":a_free,"A3_map":A,"kernel_dimension":k})
    assert len(blocks)==32
    return blocks,totals


def projection(rows, n, skip):
    pivots = echelon(rows)
    free,maps = kernel_maps(pivots,n)
    for row in rows:
        residual={}
        for j,x in row.items():
            axpy(residual,maps[j],x)
        assert not residual
    assert all(j >= skip for j in free), "nontrivial derivative-only ambiguity not eliminated"
    return [{j-skip:x for j,x in mp.items()} for mp in maps[skip:]], len(pivots)


def second_projected(data, first, cert):
    maps=[]
    row_count=0
    for tau,c in enumerate(cert):
        nv, rows=second_equations(data,first,tau)
        assert nv==c["auxiliary_columns"] and len(rows)==c["rows"]
        if c["rank_full"]==nv+10:
            check_minor(rows,c["pivot_minor"],nv+10)
            m = [{} for _ in range(10)]
        else:
            m,rank=projection(rows,nv+10,nv)
            assert rank==c["rank_full"]
            check_minor(rows,c["pivot_minor"],rank)
        assert len(echelon(m))==c["psi_image_dimension"]
        maps.append(m)
        row_count += len(rows)
    assert len(maps)==32
    return maps,row_count


def differentiate_psi_constraints(data, first, psi):
    _, _, _, bx=shifts(data)
    global_columns=[]
    rank=0
    for sigma,block in enumerate(first):
        A=block["A3_free"]
        n=block["kernel_dimension"]
        path={i:j+n for j,i in enumerate(A)}
        maps=[{**v,**{path[h]:x for h,x in w.items()}}
              for v,w in zip(block["N"],block["L"])]
        rows=[]
        for b in range(32):
            m=psi[b ^ sigma ^ bx]
            for mu,expr in enumerate(m):
                if expr=={mu:Q(1)}:
                    continue
                row=dict(maps[mu*32+b])
                for nu,x in expr.items():
                    axpy(row,maps[nu*32+b],-x)
                rows.append(row)
        pivots=echelon(rows)
        free,co=kernel_maps(pivots,n+len(A))
        for row in rows:
            residual={}
            for j,x in row.items():
                axpy(residual,co[j],x)
            assert not residual
        a_map=[{} for _ in block["A3"]]
        for i,a in enumerate(block["A3_map"]):
            for h,x in a.items():
                axpy(a_map[i],co[path[h]],x)
        rank+=len(echelon(a_map))
        global_columns.extend(globalize(block["A3"],a_map))
    return global_columns,rank


def globalize(slots, maps):
    basis = {}
    for col, mp in zip(slots,maps):
        for label,x in mp.items():
            add(basis.setdefault(label,{}),col,x)
    return list(basis.values())


def compare_euler(columns, basis):
    algebra=[]
    phases=set()
    rows=[{},{}]
    for col,vec in enumerate(columns):
        terms={}
        for row,(rn,rd,im,imd) in vec:
            real,imaginary=Q(rn,rd),Q(im,imd)
            terms[row]=(real,imaginary)
            if real:
                phases.add(0)
                add(rows[0].setdefault(row,{}),col,real)
            if imaginary:
                phases.add(1)
                add(rows[1].setdefault(row,{}),col,imaginary)
        algebra.append(terms)
    assert len(phases)==1, "Euler operator lacks one global real or imaginary phase"
    euler_rank=len(echelon(rows[phases.pop()].values()))
    for v in basis:
        first,second={},{}
        for col,x in v.items():
            for row,(r,i) in algebra[col].items():
                add(first,row,x*r)
                add(second,row,x*i)
        assert not first and not second
    image=len(echelon(basis))
    assert image==len(columns)-euler_rank
    return {"rank":euler_rank,"nullity":image,"all_descendant_polarizations_annihilated":True}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("certificate", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--euler",type=Path)
    args=p.parse_args()
    data=json.loads(args.fixture.read_bytes())
    cert=json.loads(args.certificate.read_bytes())
    assert cert["fixture_sha256"]==sha(args.fixture)
    assert cert["second_sectors"]==list(range(32))
    blocks,first=check_first(data,cert["first"])
    proj,terms=second_projected(data,blocks,cert["second"])
    rank=sum(len(echelon(m)) for m in proj)
    result={"schema":"11d-verified-descendant-prolongations-v1","fixture_sha256":sha(args.fixture),
            "certificate_sha256":sha(args.certificate),"first":first,"second_rows":terms,
            "psi_image_dimension":rank}
    print(json.dumps(result),flush=True)
    if args.euler:
        e=json.loads(args.euler.read_bytes())
        assert e["momentum_axes"]==data["momentum_axes"]==[0,1]
        vectors,_,_,bx=shifts(data)
        psi=[]
        for tau,m in enumerate(proj):
            indices=[mu*32+(tau^bx^vectors[mu]) for mu in range(10)]
            psi.extend(globalize(indices,m))
        er=compare_euler(e["psi"],psi)
        a, arank=differentiate_psi_constraints(data,blocks,proj)
        ea=compare_euler(e["a3"],a)
        assert er["nullity"]==rank and ea["nullity"]==arank
        result["null_euler"]={"psi":er,"a3":ea,"fixture_sha256":sha(args.euler)}
        print(json.dumps(result["null_euler"]),flush=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
