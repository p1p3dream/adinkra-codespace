# Exact one-term repairs for the degree-30 scalar constraint on a momentum ray

The predeclared test succeeded. With M_plus/minus and conventions in the
matching contract, descendants h0,h5 already lie in both kernels. For h10,

 U_plus(t)=h10+18923520 t^8 Theta32,
 U_minus(t)=h10-18923520 t^8 Theta32

lie in their respective kernels along the entire formal ray p=t e.
These are identities, not numerical approximate null vectors.

The normalized Omega matrix is input-major. A left action on a regular
symbol therefore becomes right multiplication by its stored matrix. For
M=g(q)[4095A +/-8B], transpose reverses the order: H[4095A +/-8B]g(q).
The possible sign reversal of q under the signed particle-hole convention
only multiplies this odd prefactor by an overall minus sign and does not
alter the kernel. On the only active columns, q=+/-8, B=2027025 and
8B/4095=3960, so the tested equation is precisely

 (H+x Top)(A +/-3960 I)=0.

All 131072 input-row/extreme-output-column entries were checked for each
of three descendants, for each branch. All residuals vanish. The raw h10
has four nonzero residuals in each branch; they are actually canceled by
the proposed correction. H0 and H5 have zero raw residuals. The Top parity
formula agrees with sequential paired antisymmetrization on all 65536
states. Every one of the 3139618 stored inactive-column entries passes
the prefactor/support check. The existing complete block-support and
Clifford-bridge receipts account for entries outside the stored blocks.

A changed repair x+1 produces four residuals in each of the six cases.
All four validation modes agree, including zero-error memcheck and
synccheck. Payload:
cc4a95ea434d70d3d83778ce86b4a1f0041273620273305c1d4dd51e332beb0b.
Normal 0.219490 s; replay 0.229208 s; memcheck 0.333449 s;
synccheck 0.372880 s. Input matrices are hash-bound to their earlier
independent construction. This gate does not recompute H A unnecessarily.

For a homogeneous operator of spinor-derivative degree 30, each term lowers
combined degree theta minus twice momentum by 30. The two terms of U have
combined degree 16, so each output theta degree has exactly one t power.
Consequently the complete t=1 matrix identity proves the full formal-ray
identity, including t=0. There is no finite-sample momentum extrapolation.

This receipt alone covers these three ray lifts. A global polynomial lift
requires an additional covariance and normalization argument. Neither
version would select the physical field content or prove irreducibility.
