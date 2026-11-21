# Integer structure bounds before kernel reconstruction

The complete PBW matrix has integer content256. Divide by that nonzero
constant and call the resulting integer matrix A. Its maximum coefficient
is3960. All5817 blocks, with maximum size222, are retained.

Exact GPU multiplication produces A^2 and A^3. Their maximum absolute
entries are15681600 and62099136000, and tr(A^2)=770140800. The conservative
bounds222*3960^2 and222^2*3960^3 fit signed64-bit arithmetic. The input bound
is checked before multiplication; the proportionality test uses signed
128-bit cross products to avoid overflow in comparisons.

There are32256 nonzero rows and the same number of nonzero columns. Thus
rank_Q(A)<=32256, while the preceding modular receipt gives rank_Q(A)>=23276.
Consequently the characteristic-zero kernel has dimension between33280
and42260. In particular it is genuinely nonzero, not solely an artifact
of finite characteristic.

The simplest proposed identity A^3=cA fails. Its selected coordinate would
give c=21952000/280=78400, but748802 matrix coordinates violate that ratio.
No projector is obtained by that formula. This negative identity check is
not a failure of the integer diagnostic, and not a no-go for higher-degree
polynomial projectors or a constraint's kernel.

All four validation modes pass and agree. Payload SHA256:
f35a6350a43b7133271b2fcf697d319d4cdc2934ebb866c1b13b6ee2c5b9c3e5.
Normal execution0.230 seconds. The exact rank and a complete kernel basis
are not established by this receipt. The next test reconstructs modular
null vectors as rationals, clears denominators, and checks A N=0 over the
integers together with their independent free-coordinate block.
