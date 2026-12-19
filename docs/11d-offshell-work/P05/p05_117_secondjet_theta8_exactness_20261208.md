# Exactness of both four-form second-order theta-eight obstruction blocks

Use the Cartan degree-zero-in-momentum Koszul operator Q0, and the closure of the literal Z modulo lower orders, as in p05_117_firstjet_165_surjection_20261208.md. The independent first-order audit 598bda86 verifies rank five in the 165 sector and additionally that the relevant constant 330 source homology vanishes (incoming/outgoing ranks 5,2 on middle dimension 7).

## New exact ranks

In internal degree 12, take the genuine Koszul arrows from exterior degrees 9 to 8 to 7 (Cartan polynomial degrees 3 to 4 to 5). The Weyl multiplicities, Koszul ranks over characteristic zero, and middle homology are:

| Spin(11) type | Dimensions | Incoming rank | Outgoing rank | Middle homology |
|---|---|---:|---:|---:|
| Four-form 330 | 18, 12, 3 | 9 | 3 | 0 |
| Hook 1430 | 40, 21, 4 | 17 | 4 | 0 |

Neither incoming arrow is surjective on the whole middle cochain space. The correct positive test is that its image equals the space of closed cochains.

## Reproduction and justification

Use the Weyl character routine mult(l,12-l,mu) from p05_117_origin_firstjet_characters_20261208.py, l=3,4,5, with orthogonal weights mu=(1,1,1,1,0) and (2,1,1,0,0). Run the adjacent p05_117_secondjet_deletion_20261208.py with p05_117_firstjet_165_deletion_20261208.py alongside it. The prime is 65521. The independent method of recovering the Koszul ranks in the first-jet note applies with the following exact compression.

If adjacent coordinates of mu are equal, the corresponding long simple raising operator annihilates the evaluated highest coefficient, and its weight against that simple coroot is zero. It therefore lies in the trivial simple-root sl2 representation for that direction. The determinant-one plane swap fixes it. Such swaps preserve the highest coefficient line in B_l and the filled spinor slot. Fold the ordered exterior masks by these signed swaps, discarding sign-inconsistent orbits. Swaps on the single spinor act on its wedge model (swapping a doubly occupied plane has determinant one); the program includes the additional exterior reordering sign for multiple spinor factors. Impose every original raising equation on these signed orbit columns. No symmetry condition beyond one necessary for genuine rational highest coefficients is imposed. Deletion of the highest spinor slot has disjoint supports for readable signed orbits, so adds one coordinate test for each such orbit.

The program prints raw masks, orbit columns, constraint rank A, augmented rank [A;P], kernel dimension, and Koszul rank lower bound, respectively. The four kernel dimensions 18,12,40,21 agree with the independent characteristic-zero multiplicities. This pins rank A over Q and identifies its kernel with the actual evaluated highest coefficients. Thus the four rank differences are genuine lower bounds in characteristic zero. In each row of the table the lower bounds sum to the full middle dimension, so Q0 squared zero forces equality and exactness. This reasoning does not lift a solution from a finite field.

## Consequence and outstanding check

Choose the common first correction w1=g(i_p v), w0=0. The quadratic right-hand side t(p)w1+pi Phi_1(p)(i_p v) is Q0-closed by the chain identity and factors through p tensor i_p v. Projecting to the two-form by contraction gives zero. The only other types are the four-form and hook tested above. Thus the theta-eight quadratic residual has a common equivariant primitive in exterior degree nine, without changing w1. This is an existence result, not a printed coefficient for the particular Maxwell primitive.

To report this as a full second-order pass for the literal family, also bind the engineering grading (all linear momentum terms of Phi acting on the ordinary 165 equation head have theta degree eight) to the actual 1386-component D used in the finite comparison. Without that binding, the rank theorem is exact for the displayed bidegree only. Even a full second-order pass is not an all-order lift or containment in the selected generic copy.
