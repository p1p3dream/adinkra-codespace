# First order passes for the Cartan restriction of the ordinary four-form equation

Under the archived polynomial comparison, the family Z(p,v)=Phi(p)(i_p v) has a Cartan primitive modulo the square of the momentum maximal ideal. One may choose w0=0. This is at the eleven-variable origin, not a test on a ray. No higher-order primitive or membership in the specific 117 copy is inferred.

## What has to be hit

The bound first-jet setup identifies the linear right-hand side as pi Phi(0)(i_p v), equivariant and in lambda^4 theta^6. As a cochain it factors through one Lambda^3(11) input, the 165. With w0=0 the first-order equation asks for a single equivariant primitive in lambda^3 theta^7 for this 165 map. This choice does not purport to exhaust earlier freedoms. Surjectivity onto all five target copies will suffice for this particular choice. The independent Weyl-character calculation gives dimensions 10 and 5 for the two multiplicity spaces; these counts alone do not imply surjectivity.

## Actual Koszul arrow on highest coefficients

Use orthogonal doubled weights. Let B_l be the degree-l coefficient space of the Cartan cone, the Cartan power V_(l omega5), and let S be its degree-one spinor. On B_l tensor exterior^i S a multiplicity column of type mu is a G-highest vector of weight mu. Project its B_l coefficient to the highest-weight line, with the spinor highest slot labelled 31 (all plus). What remains is a vector x of weight mu-l omega5 in the exterior power. This projection is injective on highest vectors: if its top coefficient is absent, take the occupied coefficients closest to the top in root height; the highest-vector equations force them to be killed on the B_l side by every simple raising operator. Such coefficients lie in the unique highest line, a contradiction.

Necessary equations on x are E_j x=0 for the four long simple roots and E_5^(l+1)x=0 for the short root. Restrict to the single simple-root string down from the coefficient highest weight. Along this edge the highest-vector equation expresses the next exterior coefficient as a nonzero scalar times E_j of the previous; the string has length <l omega5,alpha_j^vee>+1, giving the stated nilpotence. We need only necessity, not a tensor product multiplicity formula in positive characteristic.

Use the exterior basis of ordered subsets of the 32 spin weights. In a minuscule weight basis each simple raising operator flips the admissible adjacent (-,+) to (+,-), or the last minus to plus, with unit coefficient. These signs may be realized by creation/contraction on the five-slot Fock spinor, with the short root acting by right creation in the last slot. On an exterior power of this spinor include the reordering sign for every moved slot. This is what the integer constraint matrix A implements.

The Koszul differential multiplies one theta generator into B_l and deletes it from the exterior product. The only way to get the B_(l+1) highest coefficient is to multiply the B_l highest coefficient by the highest degree-one generator. No pair of lower weights can sum to the top. Normalize the top vectors using Cartan multiplication (nonzero). Thus exact differential rank is the rank of deleting slot 31 on the subspace of actual highest coefficients. This is a coordinate projection P onto the source masks containing 31, with a uniform exterior sign at fixed i and distinct remaining masks.

## Arithmetic certificate

Each row below was obtained at both primes 65521 and 65519. The parameters (i,l) name the exterior and lambda degrees.

| (i,l) | weight masks | rank A | rank [A;P] | dimension ker A | deletion rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| (7,3) | 2277 | 2267 | 2272 | 10 | 5 |
| (6,4) | 74 | 69 | 69 | 5 | 0 |

Over Q the first actual multiplicity is 10. Its injective evaluation into ker A implies rank A <= 2267. The modular lower bound gives equality, so the whole rational kernel is genuine. The augmented modular lower bound 2272 now gives rank at least 5 for the rational deletion, and the exact target multiplicity bounds its rank above by 5. This proves surjectivity over characteristic zero, not by interpreting a modular solution as a lift. The second row is a consistency check.

Replay p05_117_origin_firstjet_characters_20261208.py and p05_117_firstjet_165_deletion_20261208.py with the standard library. By surjectivity choose an equivariant preimage of the literal 165 head and precompose with v -> i_p v. This gives one linear primitive working for all v and p; the 462 and 3003 channels vanish without finding an independent w0 for each coefficient. No particular rational primitive in the original circuit coordinates is asserted in this receipt.

## Order-two setup, not a computed result

For a primitive w1(p,v)=g(i_p v) from this construction and w0=0, the next right-hand side is pi Phi_1(p)(i_p v)+t(p)g(i_p v). Both terms factor through p tensor i_p v. Of the three Spin(11) summands of vector tensor three-form (330, 55, and the 1430 traceless hook), the contraction to 55 vanishes by i_p^2=0. Thus surjectivity of the incoming differential in the 330 and 1430 channels, from lambda^3 theta^9 to lambda^4 theta^8 for the standard homogeneous comparison, would suffice for this choice. Neither surjectivity nor vanishing of the actual second obstruction is claimed. Failure of surjectivity alone cannot disprove a lift, especially without varying earlier choices.
