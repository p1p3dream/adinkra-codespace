# The opposite boost on the actual ordinary fields, gauges and sources

The determinant proof needs an actual lift relating lattices at opposite momenta, not an abstract isomorphism of their free modules. The [independent proof review](p05_full32_unramified_fock_ward-20261203.md) left the concrete source and boost conventions unchecked. Here they agree for the **ordinary archived 11D theory**. This is not a check on fictitious auxiliary fields, nor does it make the ordinary component transformations close off shell.

Let D be diagonal with entries -1 on axes 0 and 1 and +1 otherwise. It sends k+delta l to its negative at identical delta. In the literal real Majorana archive T=gamma0 gamma1 is diagonal with eigenvalues +1 and -1, each sixteen times. It squares to the identity and T gamma_mu T equals D_mu gamma_mu. Hence the constant complex spin lift is S=exp(i pi T/2)=iT. To evaluate a negative charge at a **fixed** label in the transported frame one uses the inverse S, giving -i on active labels and +i on radical ones. This is an algebraic complex boost, not a physical time-reversal assumption on arbitrary real future and past germs.

The bosonic fields transform by the induced diagonal D on symmetric two-tensors and exterior three-forms. For gravitini use D tensor S. The checker verifies the intertwining identity for the actual ordinary supersymmetry maps by comparing every nonzero coefficient of the momentum-independent map and all eleven momentum coefficients of the reverse map. It checks 19,712 and 503,360 entries, respectively. It also verifies the two opposite kinetic covariances
$$
 g_{B,F}^{T}K_{B,F}(Dp) g_{B,F}=K_{B,F}(p)
$$
on all 66 quadratic and 11 linear momentum coefficients. There are 8,745 nonzero ordinary bosonic entries and 31,680 fermionic entries. Both transposes are literal, not Hermitian conjugates. In particular the two factors of i in the fermionic congruence have product -1. Diagonal transformations also preserve all zero entries.

The gauge parameters transform by D, exterior-square D, and S in the three sectors. Applying these to the two polynomial trait coefficients gives g_field G(p)=G(-p) g_parameter in each sector. Every transformation is an integral unit over C[[delta]] and the constant spatial representatives used in the [ordinary Smith calculation](p05_full32_ordinary_unramified_smith-20261203.md) are preserved. Thus the actual gauge images are transported, as are the quotient lattices of ranks 55, 120 and 320. Conserved sources are their duals: g_field inverse transpose carries the annihilator of G(p) onto the annihilator of G(-p). This is precisely where an unmatched-lattice counterexample departs from the ordinary field prescription.

[Checker](../../../scripts/offshell11/p05_full32_ordinary_opposite_transport.py) and [receipt](p05_full32_ordinary_opposite_transport-20261203.json). SHA-256 e120c7c285bfbd188397f66fb801a8de94c1a181bf76cda573938c8b96b23ae9.
