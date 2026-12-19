#!/usr/bin/env python3
"""Test the full indexed Euler defect against a real algebraic auxiliary action."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest
from itertools import combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

D, S, F, B = 11, 32, 352, 231
PAIRS = tuple(combinations_with_replacement(range(S), 2))


def sha(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def header(path, magic, layout):
    with path.open("rb") as f:
        assert f.read(8) == magic
        fields = struct.unpack(layout, f.read(struct.calcsize(layout)))
        return f.tell(), fields


def inertia(A):
    """Exact rational congruence over independently separated support blocks."""
    n = len(A)
    support = [np.flatnonzero(r).tolist() for r in A]
    unseen = set(range(n))
    sizes = Counter()
    stat = [0, 0, 0]
    while unseen:
        j = min(unseen)
        unseen.remove(j)
        ix = [j]
        for i in ix:
            for k in support[i]:
                if k in unseen:
                    unseen.remove(k)
                    ix.append(k)
        sizes[len(ix)] += 1
        M = [[Fraction(int(A[i, j])) for j in ix] for i in ix]
        for i in range(len(ix)):
            k = next((k for k in range(i, len(ix)) if M[k][k]), None)
            if k is None:
                cell = next(((j, k) for j in range(i, len(ix))
                             for k in range(j+1, len(ix)) if M[j][k]), None)
                if cell is None:
                    stat[2] += len(ix)-i
                    break
                k, l = cell
                # Replace e_k by e_k+e_l in the active Schur complement.
                for j in range(i, len(ix)):
                    M[k][j] += M[l][j]
                for j in range(i, len(ix)):
                    M[j][k] += M[j][l]
            if k != i:
                M[i], M[k] = M[k], M[i]
                for row in M:
                    row[i], row[k] = row[k], row[i]
            pivot = M[i][i]
            assert pivot
            stat[int(pivot < 0)] += 1
            for j in range(i+1, len(ix)):
                for k in range(j, len(ix)):
                    M[j][k] -= M[j][i]*M[i][k]/pivot
                    M[k][j] = M[j][k]
    assert sum(stat) == n
    return stat, dict(sorted(sizes.items()))


def seal(root):
    froot = root/"component_fermion_closure_euler_homotopy_v1"
    broot = root/"component_boson_closure_gauge_homotopy_v1"
    eroot = root/"component_susy_euler_polynomial_v1"
    fr = json.loads((froot/"validation_report.json").read_bytes())
    br = json.loads((broot/"validation_report.json").read_bytes())
    assert fr["passed"] and br["passed"]
    fp, bp, ep = (p/"device.json.bin" for p in (froot,broot,eroot))
    qp = root/"component_susy_gauge_polynomial_v1/device.json.bin"
    hashes = {k:sha(p) for k,p in (("fermionic_homotopy",fp),("bosonic_homotopy",bp),
                                   ("Euler",ep),("six_FB_and_BF",qp))}
    for report, digest in ((fr,hashes["fermionic_homotopy"]),(br,hashes["bosonic_homotopy"])):
        assert {s["payload_sha256"] for s in report["stages"]} == {digest}
    for path, label in ((ep,"Euler"),(qp,"six_FB_and_BF")):
        assert fr["source_and_binary_hashes"][f"results/{path.parent.name}/{path.name}"] == hashes[label]
    fo, (bad,ctrl,cmax,jmax,hmax,unwritten,nc,ni) = header(fp,b"FERMEUH1","<6I2Q")
    assert not bad and not unwritten and ctrl and (cmax,jmax,hmax)==(16,96,108)
    assert nc==D*len(PAIRS)*F*F and ni==2*D*F*F
    nE, nJ, nH = D*F*F, len(PAIRS)*F*F, len(PAIRS)*S*F
    assert fp.stat().st_size==fo+2*(nE+nJ)+4*nH
    eo, es = header(ep,b"EQSUSYP1","<6IQ4i")
    assert not es[0] and es[6]==171730944
    E=np.memmap(ep,mode="r",dtype="<i2",offset=eo+2*66*232*232,shape=(D,F,F))
    R=np.memmap(fp,mode="r",dtype="<i2",offset=fo,shape=(D,F,F))
    J=np.memmap(fp,mode="r",dtype="<i2",offset=fo+2*nE,shape=(len(PAIRS),F,F))
    H=np.memmap(fp,mode="r",dtype="<i4",offset=fo+2*(nE+nJ),shape=(len(PAIRS),S,F))
    assert H.shape==(528,32,352)
    gauges=np.eye(F,dtype=np.int16).reshape(F,D,S).transpose(1,0,2)
    assert np.array_equal(E,E.transpose(0,2,1))
    for a in range(D):
        for b in range(a,D):
            assert not np.any(E[a]@gauges[b]+E[b]@gauges[a])
    assert int(np.abs(E).max())==1 and int(np.abs(R).max())<=8
    assert F*int(np.abs(R).max())<2**53
    inverse_checks=0
    for a in range(D):
        P=np.eye(F,dtype=np.float64)
        P[a*S:(a+1)*S,a*S:(a+1)*S]=0
        x,y=E[a].astype(np.float64),R[a].astype(np.float64)
        assert np.array_equal(x@y,9*P) and np.array_equal(y@x,9*P)
        inverse_checks+=2*F*F
    assert inverse_checks==ni
    forcing=[]
    for j in range(F):
        r,s=tuple(r for r in range(D) if r!=j//S)[:2]
        assert gauges[r,j].sum()==gauges[s,j].sum()==0
        assert not np.any(gauges[r].any(axis=1)&gauges[s].any(axis=1))
        forcing.append([j,r,s])

    symchecks=0
    diagonal=[]
    for pair,(a,b) in enumerate(PAIRS):
        A=J[pair]
        assert np.array_equal(A,A.T)
        symchecks+=F*F
        if a!=b:
            continue
        stat,blocks=inertia(A)
        assert stat==[31,114,207]
        d=A.diagonal()
        i,j=int(np.flatnonzero(d>0)[0]),int(np.flatnonzero(d<0)[0])
        minor=A[np.ix_([i,j],[i,j])].astype(int)
        det=int(minor[0,0]*minor[1,1]-minor[0,1]**2)
        assert det<0
        diagonal.append(dict(charge=a,pair_index=pair,inertia=stat,
            support_blocks=blocks,coordinate_witness=[i,j],
            J9_principal_submatrix=minor.tolist(),witness_determinant=det))
    assert len(diagonal)==32 and symchecks==nJ
    # The unscaled Euler contribution has a literal nonzero quotient cell,
    # independent of the choice of a polynomial gauge-lift witness.
    z=J[0,33].astype(np.int64)@E[0,:,33].astype(np.int64)
    assert z==-108 and not np.any(gauges[0,33])
    for A,expected in (([[0,1],[1,0]],[1,1,0]),([[1,2],[2,4]],[1,0,1]),
                       ([[-1,2],[2,-4]],[0,1,1])):
        assert inertia(np.array(A,dtype=int))[0]==expected

    return dict(schema="11d-component-Euler-algebraic-auxiliary-action-signature-v1",
        ring="R[p0,...,p10], before mass-shell quotient",inputs_sha256=hashes,
        old_fields={"bosons":B,"fermions":F},
        old_gauge_parameter_fields={"vector":11,"twoform":55,"spinor":32},
        generic_old_gauge_ranks={"bosons":56,"fermions":32},
        generic_old_quotient={"bosons":175,"fermions":320},
        no_new_auxiliary_gauge_in_test=True,
        tested_auxiliary_action="real block-diagonal with constant symmetric invertible bosonic Hessian",
        degree_bounds={"M_old_fermion_to_aux_boson":1,"L_aux_boson_to_old_fermion":0},
        homotopy_normalization={"stored_FB_scale":6,"archived_CF_scale":6,"H9_J9_denominator":54},
        bose_homotopy={"metric_denominator":72,"form_denominator":54},
        exact_polynomial_EG_zero=True,coordinate_inverse_coefficients_replayed=inverse_checks,
        hom_mod_gauge_constant_J_unique=True,all_input_coordinate_forcing=forcing,
        complete_J9_symmetry_cells=symchecks,all_coordinate_charge_diagonals=diagonal,
        euler_class_nonzero_quotient_cell=dict(charge_pair=[0,0],momentum_axis=0,
            output_coordinate=33,input_coordinate=33,J9_E_value=int(z),
            denominator=54,polynomial_gauge_output_forced_zero=True),
        fixed_action_adjoint_sign="A M_a = -L_a^T E",
        forced_gram_identity="J9_ab/54 = L_a A^-1 L_b^T + L_b A^-1 L_a^T",
        minimum_signature_for_fixed_sign={"positive":31,"negative":114},
        all_definite_real_Hessians_excluded_in_tested_class=True,
        invariant_indefinite_action_constructed=False,other_blocks_solved=False,
        global_off_shell_nonexistence_claim=False)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    z=seal(a.root)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["minimum_signature_for_fixed_sign"],z["complete_J9_symmetry_cells"],flush=True)
