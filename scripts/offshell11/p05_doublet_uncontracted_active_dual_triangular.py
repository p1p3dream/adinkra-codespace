"""One explicit compensated U and the exact fixed-roster dimension obstruction."""
import json
from p05_doublet_uncontracted_active_dual_invariant import bind_state
from p05_doublet_uncontracted_euler_first_bracket import adj
from p05_doublet_gauge_spin32 import Z
from p05_six_silent_one_form_exact import dm


def main():
    X,Y,C,G,h,g=bind_state()
    gr=len(G.rref(method='GJ')[1]); assert gr==278
    # P_i E_k is pure second-factor for i<k. Opposite ordered slots get the
    # complementary first-factor term, preserving every mixed sum.
    O=dm(Z(278,32))
    first={(i,k):O if i<k else X[i,k]+X[k,i] if i>k else X[i,i]
           for i in range(8) for k in range(8)}
    delta={a:first[a]-x for a,x in X.items()}
    second={a:C[a]-G*delta[a] for a in delta}
    assert all((delta[i,k]+delta[k,i]).is_zero_matrix for i,k in delta)
    assert all((G*first[a]+second[a]-Y[a]).is_zero_matrix for a in delta)
    F1={a:dm(adj(x.to_Matrix())) for a,x in first.items()}
    F2={a:dm(adj(x.to_Matrix())) for a,x in second.items()}
    def square(i,l,k):return F1[i,l]*Y[i,k]+F2[i,l]*first[i,k]
    assert all(square(i,k,k).is_zero_matrix for i in range(8) for k in range(8))
    diag=[]; witness=None
    for i in range(8):
        bad=0
        for l in range(8):
            for k in range(l+1,8):
                m=square(i,l,k)
                if m.is_zero_matrix:continue
                bad+=1
                if witness is None:
                    (a,b),x=sorted(m.to_Matrix().todok().items())[0]
                    witness=dict(square_charge=i,detector_slots=[l,k],form_cell=[a,b],residual=str(x))
        diag.append(dict(charge=i,nonzero_upper_slot_cross_blocks=bad,full_square_passes=(bad==0)))
    assert witness is not None
    even=44+2*278; odd=80+2*8*44
    assert (even,odd)==(600,784)
    print(json.dumps(dict(schema='p05-six-active-dual-triangular-control-v1',
        common_gram_sha256=g,saved_return_sha256=h,one_compensated_U='U_ik=V_i F_k^U for i<k, U_ki=-U_ik',
        G_rank=gr,same_input_slot_square_blocks_zero=64,diag_by_charge=diag,first_failure=witness,
        auxiliary_fibre_count=dict(ordinary=[44,80],auxiliary=[556,704],total=[even,odd],
         mismatch=odd-even,strict_n8_completion_on_fixed_raw_roster=False),
        scope='test of one explicit U only, not a no-go for free U in this block'),indent=2))


if __name__=='__main__':main()
