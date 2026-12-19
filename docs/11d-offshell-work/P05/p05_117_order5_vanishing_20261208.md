# There is no fifth-order obstruction space for the four-form Cartan lift

New exact result: the whole Tor_(14,18) of the 11D Cartan pure-spinor coefficient ring is zero in characteristic zero, without a type restriction. Thus once a consistent polynomial jet through order four is found on the homogeneous branch, it extends to a full polynomial Cartan primitive. No such fourth-order jet is claimed here. This tests the Cartan quotient, not generic membership in the selected 117 copy.

Use the certified regular reduction by sixteen linear forms and the Artinian quotient with Hilbert function (1,16,70,112,70,16,1) and one-dimensional degree-six socle; see p05_117_fourform_finite_obstruction_window_20261208.md for bindings. Its sixteen-variable Koszul pairing identifies Tor_(14,18) with the dual of Tor_(2,4) as vector spaces. Compute the latter directly in internal degree 4:

    Lambda^3(16) tensor A_1  ->  Lambda^2(16) tensor A_2  ->  Lambda^1(16) tensor A_3
                8960                     8400                         1792

Both matrices are the ordinary exterior Koszul deletion with signed multiplication by each deleted variable in A. These are not the archived nonzero-momentum Clifford matrices. The new script uses the archived multiplication/standard monomials at primes 32003 and 65521. Each differential is split by the monomial/exterior joint xor weight modulo the graph shift 3, with every nonzero matrix entry checked against its target block. At both primes the rank pair is (6678,1722). The archived degreewise prime-local freeness of these pieces makes both ranks lower bounds in characteristic zero. Their sum is 8400 and the composite is zero, proving exactness, not merely modular consistency. The adjacent JSON gives every block dimension, rank and matrix digest. Replay with p05_117_order5_dual_koszul_20261208.py in the research tree, with Singular, FLINT and a C compiler.

Order six has exterior degree 16 but coefficient degree four, below the Artinian socle; later exterior degrees exceed sixteen. Therefore only momentum orders three and four can still introduce an obstruction after the verified second-order pass. If both can be solved with common compatible choices, grade-bounded recursion terminates in the full exterior algebra. This does not say the resulting primitive will lie in or produce a lift into the specified 117 copy.
