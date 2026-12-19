# 11D pure-spinor oracle and T4 feasibility boundary

Date: 2026-08-25

## Question and scope

This is a non-Groebner cross-check of the present eleven-dimensional target complex. It asks two bounded questions:

1. Do independent superspace and pure-spinor formulations identify the same linearized physical spectrum and curvature sectors that our target complex is intended to reproduce?
2. Is the proposed T4 continuation from the `(11000)` hook computationally finite, and what is actually known about the five-dimensional kernel on its incoming side?

The answer to the first question is yes at the level of the on-shell spectrum and the three physical curvature sectors. The answer to the second is that the representation inventory and all level-18 incidence maps are finite and already complete, but the five-dimensional kernel is not yet a cohomology group because its incoming differential has not been constructed.

## Pinned primary sources

The source archives were fetched directly from arXiv on 2026-08-25. Hashes below pin the source text used for this audit.

| Source | Role | Main TeX SHA-256 |
|---|---|---|
| [P. S. Howe, *Weyl Superspace*, hep-th/9707184](https://arxiv.org/abs/hep-th/9707184) | The standard dimension-zero torsion constraint is on-shell; Bianchi identities produce the 4-form, gravitino equation, Einstein equation, and 3-form equation. | `6c8e59f90d0d40c3a54164d034d6d7c2d778d6da870d8eac077ecd5bb76ec334` |
| [M. Cederwall, *D=11 supergravity with manifest supersymmetry*, arXiv:1001.0112](https://arxiv.org/abs/1001.0112) | The cohomology of `q = lambda^alpha D_alpha` on the scalar pure-spinor superfield gives the linearized on-shell supergravity multiplet. | `353dffe926aa88f99cf9e1983e93c9ab541f847fe7a36bed8972f854db8b1760` |
| [K. Becker, D. Butter, W. D. Linch III, and A. Sengupta, JHEP 07 (2021) 032, arXiv:2101.11671](https://arxiv.org/abs/2101.11671) | Explicit linearized 11D component fields, physical degree counts, and curvature superfields in the `4+7` formulation with four off-shell supersymmetries. | `09644b3ea5a2e9893e794667a5745ec7163cb74516edd30cba7ed3db5299e3d3` |

The Howe and Cederwall text hashes agree with the pins already recorded in `results/adynkra_11d_first_superspace_jet.json`.

## What the oracles actually establish

### Howe

Howe proves that the standard constraint

```text
T_{alpha beta}^c proportional to (Gamma^c)_{alpha beta}
```

is sufficient to put eleven-dimensional supergravity on-shell. The ensuing Bianchi identities identify:

- a closed four-form `H_4 = d B_3`,
- dimension-3/2 torsion determined by `D H_4`, with the gamma-trace equation giving the gravitino equation,
- dimension-2 curvature and the graviton and three-form equations.

Therefore the standard-torsion complex is an on-shell oracle. A nonzero `(11000)` relaxed-torsion hook is a deformation or off-shell candidate sector. It must not be relabeled as an additional physical state merely because a finite kernel is found.

### Cederwall

Cederwall states that the BRST cohomology of a scalar fermionic pure-spinor superfield under

```text
q = lambda^alpha D_alpha,   (lambda Gamma^a lambda) = 0
```

gives the linearized 11D supergravity multiplet. The physical ghost-number-zero fields sit in the three-form superfield component, and the quadratic action gives the linearized equations of motion. The alternative vector superfield has the additional gauge equivalence `Phi^a ~ Phi^a + (lambda Gamma^a rho)`.

This is an independent on-shell spectrum oracle. It does not print our six-channel physical `K`, our `(11000)` multiplicity-space differential, or a finite traditional auxiliary-field completion.

### Becker et al.

The component seed is exactly the expected one:

| Field | Off-shell gauge-field components | On-shell physical components |
|---|---:|---:|
| frame | 55 | 44 |
| 3-form | 120 | 84 |
| gravitino | 320 | 128 |

The physical spectrum is therefore `44 + 84 | 128`. The paper identifies the physical curvatures as the 4-form field strength, dimension-3/2 gravitino torsion, and dimension-2 Riemann curvature. These give the structural targets for our `DirectCandidateFourForm`, `DirectGravitinoCurl`, and `DirectRiemann` sectors, together with their Bianchi, Euler, and Noether maps. This comparison does not promote `DirectCandidateFourForm` to the physical 4-form: its underlying `Psi_[3]` identification remains conditional in the current certificate.

The paper keeps only 4 of 32 supersymmetries off-shell and reduces `Spin(10,1)` to `SL(2,C) x G2`. Its `201|56` auxiliary fields and `376|376` total must not be presented as a full Lorentz-covariant 32-supercharge off-shell completion.

## Focused Becker three-form to `H_hat` audit

### What Becker et al. print

Becker et al. do give an explicit linearized eleven-dimensional three-form, but they give it in their own reduced `SL(2,C) x G2` prepotential basis. Their Eqs. `(2.8a-d)` split the connection into the four `4+7` components

```text
C_abc
C_ab i
C_a ij
C_ijk
```

and define them by

```text
C_abc = -1/4 epsilon_abc(delta dot-delta)
        ([D^delta,Dbar^dot-delta] X
         -(D^2+Dbar^2) U^(delta dot-delta)),

C_(alpha beta) i = -i/2 D_(alpha)(Sigma_(beta)i + Psi_(beta)i),

C_(alpha dot-alpha) ij = 1/2 [D_alpha,Dbar_dot-alpha] V_ij
                          -phi_ijk partial_(alpha dot-alpha) mathcal_V^k
                          +phi_ijk X_(alpha dot-alpha)^k,

C_ijk = 1/2 (Phi_ijk + Phi-bar_ijk) + 1/2 psi_ijkl T^l.
```

Here `X_i^a` and the paper's hatted `H_i` are partial covariantizations of derivatives of the paper's seven four-dimensional gravitino prepotentials `Psi_i^alpha`. The latter is called `T_i` by the TeX macro used in the source. Neither object is the repository's 32-component gamma-traceless vector-spinor `H_hat_alpha^a`. The paper then defines

```text
G_abcd = 4 partial_[a C_bcd]
```

and gives all five `4+7` components of `G` in Eqs. `(C.13a-h)`, with equivalent forms included for some components. Thus it supplies a complete adapter from its own seven prepotential families

```text
(U^a, Psi_i^alpha, mathcal_V^i, X, Sigma_alpha i, V_ij, Phi_ijk)
```

to its physical three-form and four-form.

The paper also fixes the relative normalization inside that formulation. Its Eqs. `(1.1)-(1.3)` print, in the same conventions,

```text
delta e_a^b = epsilon-bar Gamma^b psi_a,
delta C_abc = 3 epsilon-bar Gamma_[ab psi_c],
delta psi_a = -1/2 omega_a^bc Gamma_bc epsilon
              -1/(6*4!)
               (3 Gamma^bcde Gamma_a - Gamma_a Gamma^bcde)
               epsilon G_bcde.
```

These equations fix the normalization of Becker's `C`, `G`, frame, and gravitino relative to one another. They do not by themselves fix that normalization after a change to the repository's constrained-frame variables.

### Why this does not define an `H_hat -> A3` adapter

The missing object is not Becker's three-form formula. It is the field-redefinition and convention dictionary from the repository input

```text
H_hat_alpha^a = P_320 H_alpha^a,
alpha = 1,...,32,
```

to Becker's seven reduced prepotential families. JHEP 07 (2021) 032 does not print that dictionary. In particular, it does not provide:

1. an intertwiner from the repository's real 32-component Majorana basis and ordered `D_alpha` algebra to the paper's `SL(2,C) x G2` spinor basis;
2. expressions for `U`, `Psi_i`, `V^i`, `X`, `Sigma_i`, `V_ij`, and `Phi_ijk` as differential functions of `H_hat` and its scale and Lorentz compensators;
3. a matching of the two formulations' Wess-Zumino, local Lorentz, scale, tensor-hierarchy, and conventional-constraint gauge sections; or
4. an entrywise comparison showing that the frame and gravitino obtained from this proposed dictionary equal the source-fixed Eq. `(25)` fields already used by the repository.

This absence is structural, not just notational. Becker et al. explicitly reduce the structure group to `SL(2,C) x G2`, state that the compensator reduction has no known eleven-dimensional geometrical interpretation, and construct the connection superfields from a seven-prepotential tensor hierarchy. `H_hat` is a different, Lorentz-covariant constrained-frame semi-prepotential. Equality of the resulting physical spectra does not supply the omitted off-shell field redefinition.

Consequently, composing Becker's Eqs. `(2.8a-d)` with an inferred `H_hat` decomposition would introduce an unprinted assumption. The source fixes

```text
(Becker prepotentials) -> C3 -> G4
```

but stops short of fixing

```text
H_hat -> (Becker prepotentials) -> C3.
```

### Howe cross-check and its limit

Howe independently fixes the on-shell four-form geometry. In the conventions of hep-th/9707184,

```text
H_(alpha beta)cd = -i (Gamma_cd)_(alpha beta),
D_alpha H_abcd = -6i (Gamma_[ab)_alpha^beta T_cd]beta,
D H4 = 0,
H4 = D B3
```

after the flat scale connection is gauged away. These identities provide strong tests for a proposed adapter: its four-form must be closed, and its first spinor descendant must match the dimension-3/2 torsion with the source-fixed gamma contraction. Howe proves local existence of a three-form potential only after deriving the closed on-shell `H4`. He does not express `B3` or `H4` as a differential function of the Gates `H_hat` semi-prepotential, and potential-level gauge freedom prevents recovering such a function from `H4` alone.

The two sources therefore agree on the physical target structure and each fixes a source-local normalization. An entrywise equality of their coefficients would itself require a gamma, spinor, antisymmetrization, and field-sign convention dictionary. Neither source supplies the missing convention-fixed `H_hat -> A3` map. The repository's Eq. `(40)` `Psi_[3]` route remains a conditional closed four-form candidate, not a source-identified physical three-form. Promoting it requires either a printed dictionary, an author-confirmed convention map, or an exact derivation from a complete physical operator with all gauge sections bound.

## T4 exact representation inventory

An independent B5 minuscule-weight calculation gives

```text
(11000) tensor (00001)
  = (01001) + (10001) + (11001) + (20001),
```

with multiplicity one in every channel. The exact dimensions are

```text
429 * 32 = 13,728
           = 1,408 + 320 + 10,240 + 1,760.
```

The independent exact script used the B5 Weyl dimension formula and all 32 minuscule spinor weights. Script SHA-256: `2ea5e1da6caa7aa4101f971d91caaebd755d5f6639ac2a232dc8335393c6bc19`.

The repository has already gone beyond the original feasibility probe:

- 42 required level-18 source-kernel copies are exactly verified.
- All 77 source-target embedded maps are complete with zero residual.
- The 77 typed incidence blocks form a 439,904-dimensional direct sum.
- Exact rank, kernel, image-containment, and quotient APIs exist on that direct sum.
- No physical target gauge map has been supplied, so this is not the physical quotient.

Pinned artifacts:

| Artifact | SHA-256 |
|---|---|
| `results/adynkra_11d_level18_embedded_maps.json` | `a5730b5e146c4f5bbabe5db1162a4139e8f2a80b7cb4f6225e2c723f0bb313ac` |
| `results/adynkra_11d_level18_target_quotient_basis.json` | `0906e965524cd1d4c953eb0e7f610410078b1a66d45b7039d86b08bc31c29253` |

Thus T4 is feasible as finite exact representation linear algebra. Its expensive level-18 representation work is no longer the blocker. Physical routing through `K` and the target gauge image remains the blocker.

## Exact nullity-five boundary

The committed zero-momentum exterior-symbol map is

```text
d16 : Q^12 -> Q^7.
```

Independent rational elimination of the committed matrix gives:

```text
rank(d16)       = 7
nullity(d16)    = 5
left nullity    = 0
kernel-basis rank = 5
```

All five committed primitive integer kernel vectors are annihilated exactly. The audit script SHA-256 is `e5b15f43bc9f4f87b12fe640c71919e2e25dbe97d94a2cff7ba63570d590305e`. The input matrix is `results/adynkra_11d_level17_derivative_matrix.json`, SHA-256 `630fc8701ef7d93e9ce37cdd50be4863dba8b062b8c0112a5d88277d8ec4f5cd`.

Surjectivity has one useful consequence. For any next map `d17` satisfying `d17 d16 = 0`, `d17` must vanish on this seven-dimensional multiplicity space. Hence the bounded level-17 cohomology is zero.

The five-dimensional kernel is different. Its cohomology is

```text
H16 = ker(d16) / image(d15),
dim H16 = 5 - rank(d15 projected into ker(d16)).
```

The incoming map `d15` is absent. Therefore only

```text
0 <= dim H16 <= 5
```

is certified. Nullity five is not cohomology dimension five.

## Recommended non-Groebner image-side calculation

The next exact cross-check should operate only on the five-dimensional kernel:

1. Freeze the five primitive kernel vectors as a `12 x 5` matrix `K5`.
2. Enumerate the actual previous-stage source copies using the committed exterior inventory. Do not restrict silently to the distinguished `(00001)` and `(10001)` examples.
3. Stream each exact incoming derivative image `y` in `Q^12`.
4. Require `d16 y = 0` entrywise. Reject the entire cohomology claim if any residual is nonzero.
5. Solve `K5 c = y` exactly and retain only the five coordinates `c`.
6. Rank the resulting `5 x r` coordinate matrix over `Q`.
7. Report `dim H16 = 5 - rank` and preserve explicit survivor representatives.

This is finite rational linear algebra, not a polynomial-module or Groebner computation. It avoids constructing any further level-18 ambient objects. A rank-five incoming image would prove exactness on this bounded multiplicity slice. A smaller rank would leave exact survivors, but those survivors would become physical candidates only after their ghost number, momentum order, gauge quotient, and map into the `44+84|128` equation complex are verified.

## Proof boundary

This audit establishes agreement of the target field inventory with three independent primary-source descriptions, an exact complete `(11000) tensor (00001)` inventory, and an exact rank-seven/nullity-five bounded symbol map. It does not compute pure-spinor BRST cohomology in the repository basis, construct the missing incoming `d15`, identify a physical `K`, compute the physical target gauge quotient, or prove a finite 32-supercharge off-shell completion.
