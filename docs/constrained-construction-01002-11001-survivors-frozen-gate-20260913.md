# Exact11001 wedge on the two surviving copy combinations

Inputs: the two independently certified80-record abstract Clebsch realizations
from degree12 and degree18, the five degree14 01002 source highest fixtures,
and the sealed W/C kernel basis k=(2450,13,0,0,0), e4. All6092 bytes of the
literal record packs are compared on GPU, proving that their words and
primitive normalizations define the same abstract circuit. Their different
exterior realization receipts remain separately bound.

Reconstruct allfive coupled inputs and full degree15 wedge outputs using
114 shared PBW prefixes of depth at most10. Only16 free-spinor components
occur; the absent16 components are exactly zero by the declared record span.
Compare direct and spinor-component associations on all104875*5 coordinates.
The target weight is(5,3,1,1,1), with multiplicity3, but no normalized full
three-copy basis is needed for this surviving-space restriction.

Form exact output columns Z1=2450Y1+13Y2 and Z2=Y4. Normalize each nonzero
column by its integer content and first-coefficient sign, retaining both
signed divisors and every coordinate. Zero columns use divisor1. Verify
all209750 restricted coefficient identities and all1410055 raising equations
of the stronger five-column output. Find the exact rank of the two normalized
vectors by a nonzero coordinate and2 by2 minor, or complete zero/minor checks.
Perturb a selected normalized coefficient by+1, detect its full source-linear
combination identity residual, and restore. For two zero outputs, use a
synthetic unit coordinate and report the bounded negative explicitly.

All scientific arithmetic is GPU-only. Wedge-prefix bounds are inherited;
new restriction guards require2463*max_output<2^63 BEFORE forming Z. Normalized
rank minors require2*max_normalized^2<2^63. Divisor reconstruction is exact
because each product equals an original checked integer coefficient. Mutation
checks its additional product bound separately. The earlier<3GiB resource
bound only decreases with the shorter prefix depth.

Rank2 means ker(W) intersection ker(C) intersection ker(this wedge)=0 on the
five source copies. It does NOT mean the simultaneous commutant is scalar:
a collection of outgoing injections may still admit nontrivial compatible
endomorphisms on their target spaces. No splitting or irreducibility claim.
