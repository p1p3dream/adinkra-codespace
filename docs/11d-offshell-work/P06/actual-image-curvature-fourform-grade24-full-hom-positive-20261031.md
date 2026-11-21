# A constrained grade-24 four-form source map

The complete homogeneous grade-24 Lorentz-equivariant polynomial Hom space from an unrestricted four-form (A\in\Lambda^4V) to the scalar-source module has dimension six. One exact line, and only that line, lies in both constrained source branches (C_+\) and (C_-\). Its actual (\widehat F\) image has rank 330 at generic nonnull momentum. This is a four-form source embedding, not a physical-null 84 certificate, a curvature-generator relation map, or a supersymmetry chain map.

## Full Hom basis and normalization

With (L) the invariant two-form, (Z_r) the correctly raised gamma (r)-form source, and (n-2q=24), the B5 character inventory gives dimensions (1,1,3,1,0) at momentum orders (q=0,1,2,3,4). The six channels in the order used below are

| coefficient | source map |
|---|---|
| (c_0) | ((L^3/3!)\wedge Z_4(A)) at theta24 |
| (c_1) | ((L^2/2!)\wedge Z_3(i_pA)) at theta26 |
| (c_{2a}) | (L\wedge Z_4(p^2A)) at theta28 |
| (c_{2b}) | (L\wedge Z_4(p\wedge i_pA)) at theta28 |
| (c_{2h}) | the unique theta28 (10002) hook channel |
| (c_3) | (Z_3(p^2 i_pA)) at theta30 |

The (10002) source was constructed from the exact theta4 seven-column highest-weight kernel, rank six, then lifted by (L^{12}/12!\) to theta28. Its Spin(10) transverse 210 line is an exact nine-path PBW descendant, with 44 terms and all five D5 raising checks. The field hook projection of (z\otimes(z\wedge A)) is nonzero for transverse (A), so this is a genuine independent channel. The correctly raised four-form uses (B_4Z_4=-16), while the contracted three-form uses (B_3Z_3=16). The hook source requires the contragredient D5 weight, obtained by the exact charge/Weyl transfer before the cyclic top bridge. An initial highest-weight payload failed before assembly because it had the opposite target weight; it was rejected, not used as a negative result.

## Two irreducible screens

At (p=z\), (p^2=1), the input decomposes under Spin(10) as (\Lambda^4V_{11}=210\oplus120).

For transverse (A=v_1\wedge v_2\wedge v_3\wedge v_4), the (q=1), (q=2b), and (q=3) channels vanish. All (M_+\) and (M_-\) rows vanish for the remaining three columns. Their (N_{\rm old}\) residual has rank two. In column order ((q0,q2a,q2h)), cells 10607 and 11969 are

```
[133120, -199680, -37440]
[     0,       0,  58240]
```

The all-cell identity is (3N(q0)+2N(q2a)=0). Thus transverse membership requires ((c_0,c_{2a},c_{2h})\propto(3,2,0)). The new 4290 channel is genuinely present but its coefficient is forced zero. The surviving (\widehat F\) image is nonzero: for ((3,2,0)), cell 90876 is (-6842880).

For longitudinal (A=z\wedge v_1\wedge v_2\wedge v_3), the two (q=2) four-form channels agree on the input. Their common response and the (q0,q1,q3) responses were streamed as four exact columns. In the order ((q0,q1,q2\text{ common},q3)), their (M_\sigma,N_{\rm old}\) residual has rank three in each branch. A primitive kernel is ((-3,-10,24,154)), verified on every row. Taking the transverse relation into account yields the unique six-channel coefficient vector

```
[-3, -10, -2, 26, 0, 154].
```

The longitudinal (\widehat F\) image of this vector has 548 nonzero cells; cell 77186 is (1140480). The transverse image has 80 nonzero cells, with cell 90876 equal to (6842880).

A five-by-five exact minor across the transverse and longitudinal residuals, excluding the free (q3) column, is (-6912277236876727812096000000) for (C_+\) and its opposite for (C_-\). The transverse hook-only row makes the determinant independent of uncomputed longitudinal 4290 entries. The displayed kernel gives rank at most five, so the minor proves exact rank five and uniqueness of the line in the full six-channel Hom space.

## Coverage, globality, and limits

Each transverse column covered the complete 1,312,584-cell target highest-weight operator block. Each longitudinal column covered the complete 1,639,960-cell block. Exhaustive 65,536-state Fock-key enumeration showed all other allowed even degree shifts have zero cells for these weights. Normal, replay, memcheck, and synccheck outputs were byte-identical for every column, with zero sanitizer errors. One-coefficient source mutations changed both (\widehat F\) and (N_{\rm old}\) on the hook column and (M_+\) and (N_{\rm old}\) on the longitudinal (q0) column.

The source maps and constraint/image operators are Lorentz-equivariant. At (p=z), the 210 and 120 are irreducible and inequivalent, so exact highest-vector residual vanishing gives vanishing on all 330 input directions. Nonzero (\widehat F\) images on both highest vectors give injectivity on each irreducible, hence rank 330. Under (p\mapsto tp,D\mapsto\sqrt tD), formal degrees (k=(8,6,4,2)) and momentum degrees (q=(0,1,2,3)) all scale as (t^{q+k/2}=t^4). The unit nonnull Lorentz orbit plus this dilation covers the nonnull locus; polynomial density extends the source constraint identity to null momentum and the origin. This is a polynomial identity, not a claim that the null image retains the physical 84.

The exact seal is [`actual-image-curvature-fourform-grade24-full-hom-positive.json`](actual-image-curvature-fourform-grade24-full-hom-positive.json), SHA-256 `14e09030d0fc2867e1ce2139033cbe3c6ca6b4ecfcdad86cb7e7b72f69c2ca40`. The next gate is intrinsic null-DVR retention of the physical 84 and compatibility with the old curvature relations and equation selector.
