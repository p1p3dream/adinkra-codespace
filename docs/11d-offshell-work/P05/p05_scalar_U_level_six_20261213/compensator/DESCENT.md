# Keeping the first derivative after removing the top images

Use the singlet situation of [BEYOND117](BEYOND117.md): W0 is d
trivial transverse representations, W1 is (d+c)S, P=Ann(R)/L has
e=c-d copies of S. Let Lj be the span of j lowering charges X on
W0. Write F for the normalized single-sign first derivative returning
one height, so FX+XF at the same label q is |q|² on the layers used.
All heights here are above the possible error at 4. No derivative
on the entire quotient by all Lj is assumed.

**Two projections suffice.** First F(S)L2 lies in L. Indeed

    F(u)X(v)X(w)t mod L

is alternating in v,w and vanishes on u=v by the normalized square:
both |v|²X(w)t and X(v)F(v)X(w)t lie in L. Thus it factors through
Λ³S times W0. [Λ³S has no S](transverse.log). Next,

    F(u)X(v)X(w)X(z)t mod L2

is alternating by the same argument, now using F(S)L2 contained in L.
Λ⁴S has neither a singlet nor a 36. In particular the projection to
either grade 0 or grade 2 of W2/L2 is zero. It need not vanish in
grade 4.

Take any spinor line in P. Choose a Spin(9) section into Ann(R). Read
the image under X in W2/L2. Because F sends L2 into L, projection
of F(q)X(q) back to that line along L gives the same three profile
tests as on a top spinor; X(q)F(q) lands in L. For a grade 0 or 2
output p on W2 killing L2, both p F(u)X(v) and p X(u)F(v) kill L2
by the preceding two projections. Thus the alternating row calculation
of [THREE-KERNELS](THREE-KERNELS.md) is valid on the reduced inputs:
X(v)²=0 on a representative and

    p X(u) F(v) X(v) z = |v|² p X(u) z

since the difference uses X(u)L. Hence on every line at least three
grades occur; 0 requires 2 and 3, and absence of 4 requires 0.
Consequently the grade 2,3,4 kernels on the multiplicity of P are
a direct sum. If l_j are the resulting three ranks, their sum is
at least 2e. Apply this also to the indexed dual, with ranks r_j.

**Capacities.** Write f,t,u for the numbers of 120, exterior 210,
paired 252. S tensor S contributes c in each grade. Λ²S contributes
d copies of grades 2 and 3. The Spin(8) tails 28, 56, paired middle
forms lift to G2-G1+G0, G3-G2+G1-G0 and G4-G3+G2-G1+G0.
There is no other grade 2,3,4 contribution in the stated band.
The two original length-two images use d each in grades 2 and 3
by [the projection proof](WINDOW1058.md). The swap uses d of each
type and adds even after enlarging by the spares. Thus separately

    g2 = d+c+f-t+u ≥ 3d + l2 + r2,
    g3 = d+c+t-u   ≥ 3d + l3 + r3,
    g4 = c+u       ≥  d + l4 + r4.

The minus t in grade 2 is essential. Summing gives

    2d + 3c + f + u ≥ 7d + 4e = 3d + 4c,   hence f + u ≥ c + d.

This is a necessary inequality only. In the applications d≤4; the
two-letter nonvanishing used in the projection proof needs only d<16.

## Mixed derivative on the same reduced inputs

There is also a transfer rule, not needed for the preceding sum.
Let a in S tensor P lie in the kernel of the reduced X; take b in
S tensor P* in the opposite reduced kernel. Lift them to tensors with
coefficients in Ann(R), Ann(L) respectively. The resulting X and
transposed Y contractions land in L2 and R2. Subtract tensors with
coefficients in L and R to kill these contractions exactly. Neither
adjustment changes the pairing of (gamma_i tensor 1)a with b.

Now contract the differentiated mixed bracket with these two tensors.
The two derivatives of YX vanish by the corrected kernel conditions;
the two derivatives of XY vanish since the input coefficients are
killed by every Y and the output covectors kill every X from W0.
The result is that the pairing is zero for every transverse i.
Thus the gamma transfer argument applies to the spares too; it is
not a claim of strict brackets on a new module.
