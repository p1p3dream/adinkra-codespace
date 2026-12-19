# The positive 120 and spinor pair: a null obstruction on the saturated scalar trait

**Decision.** Keeping the single ordinary wave in the special Euler kernel forces at least **5,632 additional bosonic and 5,632 additional fermionic kernel directions** on this trait. This rules out a regular, generically nondegenerate Ward kinetic on this particular bare field lattice as the desired presentation. It does not count propagating poles. It is not an inference from the pole of a rational projector.

## Bound the full mixed lattice before testing a row

Use the fixed scalar trait and its opposite: the raw transport D_s multiplies a PBW component of radical theta degree r by s^(2r). The generic reference space is constant before transport. For any such subspace, split its descending filtration by first nonzero radical degree. A basis with independent initial terms in each degree gives primitive lifts s^(-2r) D_s v; these span the saturation inside the raw lattice. Indeed any putative linear combination with a pole has nonzero initial term by independence. This describes the trait intersection, not a theorem about specialization of global sections.

Enlarge provisionally to both 120s and both 16s (right exterior degrees 2,14 and 1,15). A depth upper bound on this envelope applies to every selected subspace, with all cancellations between its sectors allowed. In the active/spectator oscillator model the singleton and pair creation words give Schmidt matrices proportional to a_A, for subsets A of size 1 or 2. The complementary words give the same matrices multiplied by the active volume, up to individual nonzero column phases: the full creation word is the volume and deleting A gives its Clifford complement. All four input families in the envelope are independent. In the [partial-trace frames](p05_full32_scalar_trait_degree_bound-20261203.md) the spectator coefficient indexed by I is, up to parity and common phase, the sum of a_A a_I psi_A. Moving the volume through a_I in the complementary copy gives the relative sign (-1)^|I|, with any extra sign from moving through a_A fixed by its column. Therefore the even and odd panels act on two invertible, independent recombinations of the two sets of coefficients. Factors from the spectator parity in the tensor product change only a common factor or a column sign for fixed I-parity.

Work first on the regular active Clifford module. In the total XOR-zero sector take psi_A = c_A a_A. The coefficient of a_I in a_A a_I a_A is (-1)^(|A||I|+|A|(|A|-1)/2) times (-1)^|A∩I|. The first sign is constant by column within each panel. Right multiplication by an invertible word transfers the calculation to every XOR sector; injectivity on the regular module implies it on each simple summand. The checker verifies the sandwich signs by literal word multiplication for every row and column. The cumulative ranks on the 136 singleton/pair columns are:

| Radical degrees retained | Rows | Exact rank |
|---|---:|---:|
| 0 | 1 | 1 |
| 0,2 | 121 | 121 |
| 0,2,4 | 1941 | 136 |
| 1 | 16 | 16 |
| 1,3 | 576 | 136 |

Every rank reaches the elementary dimension bound modulo 101, so it is exact over characteristic zero. No nonzero vector can start above radical degree four, including in the changed W152. Opposite conjugation and reversion preserve degree.

## A pure 120 row which cannot pair at null

On restriction to the transverse Spin(9), the spectator oscillator is 44+84+128. The chosen right 120 is 36+84, while each right 16 restricts to 16. Thus only the 84 match supplies an ordinary active-Clifford and Spin(9) module, once. The selected positive exchange line is precisely W2 in the [ordinary Ward calculation](p05_full32_scalar_ordinary_ward-20261203.md); it has initial degree two on both signs. The constant active and rotation symmetries preserve the filtration, so the ordinary multiplicity remains one in the associated grading. Its primitive row pairs with its ordinary opposite as s^24 a(s) times a unit, where a is the rest multiplicity coefficient on the single 120. No kinetic coefficient between this 120 and either inequivalent spinor is allowed by the timelike little group and the Ward identities. The spinor kinetic is otherwise unrestricted here. Retention of the ordinary kernel requires ord_s(a)>-24 (or a identically zero).

Take the rest vector v obtained by applying **only the positive 120 projector** to the top radical word. The [selector receipt](p05_full32_scalar_one120_selector-20261203.json) gives its empty component as 3/4096: the entire spinor pair contributes zero to that entry. Thus D_s v is primitive and at s=0 has a nonzero grade-zero class. Against any opposite primitive s^(-2k)D_s w its pairing has the factor s^(32-2k) a(s): transport contributes s^32, the row has depth zero, and only w's 120 component couples to v at rest. Since k<=4 this vanishes at null whenever the ordinary kernel is retained, even if w mixes the sectors. This is a whole row of the kinetic, not just a zero diagonal entry.

Grade zero is End(S_active) with commuting multiplicity S_active dual, of transverse type 44+84+128 and with no singlet. Its intersection with the null kernel is invariant under the active Clifford action and Spin(9), and the row just constructed makes that intersection nonzero. It therefore contains at least 44 copies of the 256-dimensional active module, each with 128 components per parity. These directions do not include the ordinary multiplicity singlet. If the kinetic is generically nondegenerate, a regular gauge image annihilated identically by it must vanish in the torsion-free bare lattice. A degenerate generic kinetic with an actual gauge quotient, or a changed field complex, requires a different test.

## A constructive filter for a successor

If a larger scalar selection keeps this decoupled 120 coefficient, the same ordinary degree-two primitive frame and a simple ordinary zero in delta=s^4, then ord_s(a)=-20. To pair the pure depth-zero row to a unit at null requires an opposite primitive of **depth six** with nonzero rest 120 pairing: 32-2k-20=0. Depth five is insufficient, and a nonzero rest pairing beyond six would instead violate regularity. Thus before fitting any larger scalar inventory, test whether the filtration really supplies such an opposite primitive and evaluate its 120 projection against this row. A character match, depth six in an orthogonal sector, or another timelike fit does not pass. A different gauge quotient can evade this filter, but must exhibit the gauge image that removes the class.

[Checker](../../../scripts/offshell11/p05_full32_scalar_152_depth.py) and [receipt](p05_full32_scalar_152_depth-20261203.json). Run the checker with python-flint and SymPy; compare standard output byte-for-byte with the receipt. SHA-256: c7122b2807f9c9cbe708560a6c7cc3acf5d778d0ebbeba55930e269a7077f062.
