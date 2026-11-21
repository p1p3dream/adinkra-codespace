# Next construction after the fixed-target stopping theorem

## Decisions already made

- The old PA15 candidate span is excluded in the tested global routes.
- The frozen direct-spinor h/psi target cannot furnish the required spin-two
  null image at the stated weights.
- The full polynomial-local strict-parent class into the unchanged component
  target has zero physical image, independent of derivative order.
- The physical on-shell 128|128 fibre closes under all 32 supercharges.
- The component closure defect has a unique constant symmetric-charge Euler
  factor, now given explicitly and checked on the GPU.

Do not turn the next step into another parent-inventory enlargement with the
same target and the same strict intertwining requirement.

## Route A: a genuinely off-shell auxiliary target

Keep the existing physical fields, but enlarge both the target space and its
SUSY transformation matrices. Gauge invariance remains strict. The target
algebra must close before imposing Euler equations.

At generic non-null momentum, all 32 supercharges have a nondegenerate
translation form. Over the complex numbers the target quotient is a graded
Cl32 module, with any nonzero summand containing at least 32768 bosonic and
32768 fermionic coordinates. If the present independent quotient coordinates
175|320 are retained, that requires at least 32593 additional bosonic and
32448 additional fermionic quotient coordinates. These are necessary generic
representation bounds, not raw Lorentz-component counts or an existence proof.
They do not apply to an on-shell null fibre or a construction with only a
subset of the supercharges closing off shell.

The existing Euler factor supplies only an old-fermion block correction. An
acceptable auxiliary proposal must also specify and check:

1. the auxiliary-to-old and old-to-auxiliary maps;
2. all mixed closure blocks;
3. the auxiliary-to-auxiliary closure blocks;
4. Lorentz covariance, engineering weights, locality, and gauge relations;
5. the reduction back to the physical on-shell theory.

The 1760 fermion and the 429/4290 bosonic images are useful channels, but they
are not remotely a full 32-supercharge off-shell target by themselves.
An inventory meeting the dimension lower bound is still not a construction.

## Route B: an on-shell constrained source or resolution

Keep the physical target, but state explicit source equations or a resolution
of those equations. SUSY compatibility may hold on that constrained object,
not as an identity on arbitrary unconstrained source components.

Required deliverables:

1. a source constraint differential, not just its representation character;
2. constraint compatibility with SUSY and source gauge equivalence;
3. a nonzero map into the full target Euler kernel modulo gauge;
4. a proof of surjectivity onto 44+84|128 at nonzero null momentum;
5. a kernel/gauge identification sufficient to state the physical equivalence.

If compatibility is formulated using Euler homotopies, record those maps and
higher compatibility equations explicitly. Do not weaken F K=0 and do not
replace the full Euler target by its gauge quotient. The latter loses 32
fermionic constraints at the tested null momentum.

This route can address a physical on-shell construction and irreducibility.
It is not a full off-shell formulation, and must not be advertised as one.

## Boundary control before committing either route

The complex chiral-module fibre control tests the same distinction in a known
small setting: an auxiliary-complete target closes off shell, removing its
auxiliary triggers the fixed-target obstruction, and a constrained null source
still gives a nonzero invariant physical subspace. This prevents treating the
fixed-target theorem as a claim that auxiliary completion or constrained-source
constructions are categorically impossible.
