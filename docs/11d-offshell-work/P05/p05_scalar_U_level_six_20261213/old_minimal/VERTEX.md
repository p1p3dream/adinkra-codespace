# Old minimal: two different specializations

This is an additional check on the [null parity control](README.md), not a replay of its normal samples. Set **all** momentum entries to zero in the same 72-coordinate superspace operator. The original gauge rows and kinetic terms are unchanged. [vertex.rs](vertex.rs) keeps the definitions from old.rs through gauge_rows. Its explicit assertion distinguishes the vertex from diag(1,0).

| fibre | gauge | quotient | kinetic rank after gauge | physical kernel after gauge |
|---|---:|---:|---:|---:|
| non-null | 24+24 | 12+12 | 12+12 | 0 |
| nonzero null | 24+24 | 12+12 | 10+10 | 2+2 |
| origin | 20+20 | 16+16 | 6+0 | 10+16 |

At the origin, the four charge images together span the raw kinetic kernel of dimension 66, and the 40 gauge directions are in it. The operator pairs the four top H slots and the two top chiral slots nonsingularly. These leave a six-dimensional auxiliary quotient, purely even and annihilated by the charges. [Literal log](vertex.log).

Independently, at timelike momentum write [n] for the SU(2) irrep of dimension n. The vector restricts to [1]+[3], the spinor to twice [2]. Subtract one vector gauge parameter from the symmetric square and one spinor from the vector-spinor. Retain the auxiliary vector and two scalar auxiliaries. The resulting character factors, with parity, as

    (2[1] | [2]) × (2[1] | [4]).

The first factor is the simple long charge representation. The [weight comparison](vertex_audit.log) rejects a parity exchange. The vertex count is 24+8−6=26; omitting the parameter jump gives the wrong result. This does not identify the two different helicity pairs as one simple, nor does it require that the little-group character lift uniquely to four-dimensional Lorentz representations.
