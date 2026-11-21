# Quartic charge reconstruction worknote

September12,20:31 UTC. Needed for the finite W-to-G A4 block; not itself
an A4 coefficient construction. The previous unsigned quartic orbit
inventory does not settle stabilizer signs.

For T_i:W_i -> G_(i+3), let K be the XOR of the target G mask and the
two source Weyl masks. The normalized finite spin action is c_A S_A on
xi, with c_A^2=eta_A. Because c_A^4=1, equivariance requires

    T(S_A xi)=chi_A(K) T(xi).

For each ordinary quartic monomial, the coefficient transforms by
chi_A(K) times its four actual signed-permutation signs. A coefficient
on a canonical orbit representative is free only if EVERY stabilizer
acts with sign+1. Otherwise the whole orbit coefficient is forced zero.
Unlike cubic translation orbits, quartic ones can have nontrivial
stabilizers, so testing only one transporter per monomial is insufficient.

Planned exact test:

1. Read all52360 quartic monomials and1768 canonical representatives from
   the sealed unsigned inventory, together with its pinned word action.
2. Impose all zero-shift words and all common-XOR stabilizers for each
   of2048 tensor characters K. Record every allowed or forbidden orbit.
3. Build signed reconstruction using one canonical transporter.
4. On every allowed orbit, compare every one of the1024 even words with
   that reconstruction, not only32 chosen translation representatives.
5. For every forbidden orbit, retain an actual stabilizer word with
   sign-1 as an exclusion witness.

The finite group law is already checked in the incoming chain. This
constructs the entire finite-subgroup-equivariant quartic coefficient
space. Full Lorentz covariance and actual A4 closure equations remain
additional conditions. None of this proves off-shell completion.

## Prototype result

The prototype passes with104720 allowed character/orbit pairs and3516144
forbidden pairs, each with an actual negative-stabilizer witness. It
checks107233280 full even-word covariance relations. Per-character
coefficient dimensions range from51 to187. Ordinary wall0.31s.
This is unsigned inventory plus COMPLETE signed stabilizer reconstruction
at prototype level, not an A4 operator. Full validation is still pending.
