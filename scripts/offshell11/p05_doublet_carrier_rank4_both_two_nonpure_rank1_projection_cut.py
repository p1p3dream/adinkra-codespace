"""Check the fixed-left y3=5 cut over Q(i), using only profiles and projections."""
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_locus import code_for, run


def main():
    head, sep, _ = code_for("finite").partition("matrix kc[4][1]")
    assert sep and "matrix rr=nf(R*uv);" in head
    proof = """
ideal proj; int j;
for(j=1;j<=12;j++){proj[j]=rr[j,1];}
setring r;
ideal cut=F,imap(q,proj);
ideal base=std(F); print(vdim(base));
matrix cert=lift(cut,ideal(1)); matrix check=matrix(cut)*cert;
print(check[1,1]==1); quit;
"""
    assert run(head + proof) == [4, 1]
    print("profile length 4; projection-only unit identity verified over Q(i)")


if __name__ == "__main__":
    main()
