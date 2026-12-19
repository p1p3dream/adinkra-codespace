# What the published counts test, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Comparison contract

[STRICT-VISIBLE](STRICT-VISIBLE.md) asks if *both* the regular
component test at zero and absence of saturated invariant
intermediate ranks can hold. Its negative answer does **not** say
there is no covariant off-shell formulation, no action, or no set of
auxiliaries. A proper invariant submodule need not admit a covariant
projection onto it, or permit eliminating any field in a Lagrangian.
[The two kernels](TWO-KERNELS.md) even show how two generically
disjoint parts can each contain the punctured wave in specialization.
The result concerns the full translation algebra on the gauge quotient
**before** imposing equations. Here is how to compare the tests.

## B. Sources and distinctions

1. [Siegel and Roček, Phys. Lett. B 105 (1981) 275-277](https://www.sciencedirect.com/science/article/abs/pii/037026938190887X)
   apply counting to four-dimensional N=4 Yang-Mills. In the
   [explicit reconstruction, eq. (2.1)](https://arxiv.org/pdf/1610.07822#page=6),
   the original 16 fermions per gauge dimension plus pairs of
   auxiliary spinors in the allowed R representations would have
   to obey 16 + 32 n = 128 m. There is a contradiction modulo 32.
   This is **not** an 11D supergravity calculation. Our proof
   likewise uses non-null Clifford representations, but uses neither
   the R symmetry nor paired auxiliary fermions. It compares the
   highest two Spin weight levels with the first momentum jets of
   the bracket, not just the total number of components.

2. [Rivelles and Taylor, Phys. Lett. B 121 (1983) 37-42](https://www.sciencedirect.com/science/article/abs/pii/0370269383901971)
   address higher-dimensional theories by fermion counting. Their
   abstract singles out central charges and explicit Lorentz
   covariance for maximal theories.
   [Cederwall et al., introduction, p. 3, refs. 21-22](https://arxiv.org/pdf/hep-th/0409107#page=3)
   distinguish two claims: maximal supergravity passes the earlier
   Siegel-Roček test; they read the later argument as evidence
   against a linearized off-shell **quadratic Lagrangian** in 11D
   without central charges. The comparison here uses the publisher
   abstract and that explicit 11D discussion, not a reconstruction
   of unstated assumptions in the paywalled derivation. In particular
   the crude hypothetical count 320 + 64 k = 32768 n, starting from
   transverse vector-spinors and adding pairs of 32, has the solution
   k=507, n=1. It is **not** an attribution of this equation to
   Rivelles and Taylor. The common assumptions are covariance and
   the unextended algebra in the original tests. The visibility proof
   needs no Lagrangian but adds a condition on invariant ranks and
   the origin. And [the extension argument](BOUNDARY117.md) does
   not claim that central charges cure a counting obstruction:
   it rules out the standard commuting tensors as a cure for this
   particular rank obstruction at finite rank over the same momenta.
   For which tensors occur see [Townsend, eqs. 41-42](https://arxiv.org/pdf/hep-th/9612121#page=24).

3. [Nishino and Gates, hep-th/9602011, abstract and introduction](https://arxiv.org/pdf/hep-th/9602011#page=1)
   investigate an auxiliary spinor superfield and superspace Bianchi
   identities through engineering dimension one. That calculation
   is not a construction of a finite gauge-quotient module with the
   visibility and rank properties. [Howe, Weyl Superspace, pp. 6-7](https://arxiv.org/pdf/hep-th/9707184#page=6)
   discusses a field redefinition removing the dimension-one-half
   terms under the specified dimension-zero constraints and obtains
   the on-shell interpretation. [Gates and Nishino, hep-th/0101037,
   discussion of the frame and compensator](https://arxiv.org/pdf/hep-th/0101037#page=9)
   dispute the applicability to Poincaré supergravity. These arguments
   concern which supergeometries and transformations one admits.
   Our proof neither fixes that torsion ansatz nor settles this dispute.
   One would have to construct the linearized fields, gauge image,
   operators and observations to invoke it. As a further contrast,
   [Becker, Butter, Linch and Sengupta](https://arxiv.org/abs/2101.11671)
   make **four** supersymmetries off shell. The 32-charge bracket
   used in our proof is then not an input.

4. [Gates, Hu and Mak, arXiv:2002.08502, Table 1 and discussion](https://arxiv.org/pdf/2002.08502#page=13)
   count the components of **one unconstrained scalar superfield**.
   Its 32 exterior variables give 2^32 = 4,294,967,296 coefficients,
   equally divided by parity. This is the same total as the PBW rank
   of the polynomial supertranslation algebra over translations.
   It is not its simple dimension or a universal lower bound on
   fields after gauge. At non-null momentum the geometric algebra
   is Mat(2^16); a simple has 65,536 total, 32,768 per parity.
   At nonzero null momentum 16 active labels give Mat(2^8) after
   killing the radical; the ordinary wave has 256 total, 128 per
   parity. None of these numbers tells whether the multiplicity
   space carries both little-group central parities. Nor is a
   component count, a pinned carrier or selected-column rank a
   substitute for an invariant-submodule argument.

## C. Cross-check

The component baseline for 320 is [EQUATION495](EQUATION495.md);
the simple dimensions follow from the rank of the bracket, not
from choosing an action. The [small integer reader](ten_boundary117.rs)
checks the 320 example and the tensor dimensions. The citations above
identify the particular statements used, not an independent replay
of the published no-go derivations.
