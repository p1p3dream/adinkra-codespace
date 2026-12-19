# Eq. (40) holonomy to physical three-form: source-bridge decision

Date: 2026-10-31. Scope: the original 11D physical F/K route, not the off-shell component import. This note does not identify equal Lorentz representations as equal fields.

## Source finding

The primary [Gates and Nishino source, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037) calls `Psi_[3]` a **holonomy 3-form of the eleven-dimensional superspace vielbein** in Table 1. It says these holonomy forms act solely on the spinorial frame. The same paragraph separately notes that the component three-form has 165 degrees of freedom. The shared dimension is not an equation between the two objects. Eqs. (39)-(40) and the text immediately following them determine `Psi_[3]` algebraically from `D H` by conventional constraints on the dimension-zero `X` tensors. They do not extract a component `A_3`, set `A_3 = Psi_[3]|`, or normalize a physical `G_4` against the frame and gravitino. The source leaves the scalar superfield `Psi` and `H_alpha^a` as independent true variables after these conventional constraints. The inspected official TeX gzip has SHA-256 `9405ca44a0036567cf86bfbc89de097d8b064612c314b28f31d614e4553a4453`.

The independent physical law is explicit in [Becker, Butter, Linch and Sengupta, arXiv:2101.11671](https://arxiv.org/abs/2101.11671), Eqs. (1.1)-(1.3): its component three-form `C_3` has `G_4=dC_3`; the same equations give the frame, three-form and gravitino supersymmetry transformations with one relative normalization. Its Eq. (2.8) and appendix C extract `C_3` from a different `4+7` prepotential system. The existing focused audit in `docs/adynkra-11d-pure-spinor-t4-crosscheck-20260825.md` documents those maps and explicitly finds no dictionary from the Gates-Nishino `H_hat` to those prepotentials. [Becker et al., arXiv:1709.07024](https://arxiv.org/abs/1709.07024), §2.1, independently labels the physical component `C_{mnp}` and states `F=dC`, but likewise uses a `4+7` tensor hierarchy rather than an `H_hat` identification. Neither source supplies the missing equality.

The separate [Cioroianu, Diaconu and Sararu component laws, arXiv:0901.4860](https://arxiv.org/abs/0901.4860), Eqs. (235)-(238), and [their free-field convention, arXiv:0901.3651](https://arxiv.org/abs/0901.3651), Eq. (130), provide another normalized physical `A_3` and flux law. `docs/11d-offshell-work/P00/source-equations.md` and `source-signature-adapter.md` pin the source's opposite metric signature, unweighted brackets and remaining real-structure/Fourier conversion. Those laws are a component benchmark, not a prepotential-to-`A_3` map. No explicit identification or relative normalization of Gates-Nishino `Psi_[3]` with a physical `A_3` was found in these inspected primary sources. This is a scoped source finding, not proof that no such identification exists anywhere.

## The minimal missing diagram

Let `S` be the allowed constrained source-jet module, including `H_hat`, the independent scalar, the conventional Eq. (40) solutions and the specified source gauge quotient. The known projection is

```text
S --P_40--> Lambda^3 V --d=p wedge--> Lambda^4 V.
```

The physical diagram instead needs a component extraction `E_A:S -> Lambda^3 V`, in the **same** field and spinor convention as the source-derived frame extraction `E_e` and gravitino extraction `E_psi`:

```text
                         E_A                    d
S / source gauge ----------------> A_3 / d Lambda_2 ----> G_4
      | E_e, E_psi                    | Q_epsilon
      v                               v
  (e, psi)               delta A_abc = 3 epsilon-bar Gamma_[ab psi_c]
```

The source supplies a source-fixed vector-spinor frame coefficient from Eq. (25), implemented as `apply_eq25_fermionic_frame` in `src/eleven_dimensional_physical_curvature.rs`. This is not automatically the physical gravitino after all compensator, scalar, local-Lorentz and reality choices. Likewise Eq. (40)'s `P_40` is a holonomy projection, not `E_A` by definition.

For a proposed scale `c`, the exact claim to test is

```text
d E_A = c d P_40,                    (curvature identification)
E_A - c P_40 = d B_2,               (stronger local potential equivalence)
d E_A K_source = 0,                 (source-gauge descent)
d (Q_epsilon E_A - 3 epsilon-bar Gamma_[2 E_psi]) = 0.
```

The final relation is the curl of the physical component law in Becker et al. Eq. (1.2), so it does not mistake a pure `d Lambda_2` supersymmetry compensator for a failure. In the same convention one must also check Eq. (1.1) for `E_e` and the metric/flux terms of Eq. (1.3) for `E_psi`; these bind `c` relative to the other sectors. The displayed `3` follows that source's antisymmetrization convention and must be converted explicitly if the Gates-Nishino or frozen-array convention differs. The Cioroianu component laws offer an independent cross-check once their real/signature adapter is settled.

## Fastest falsifiable calculation

1. Freeze one explicit common Fourier, Clifford, charge-conjugation, component-field and supersymmetry-parameter convention. Include the scalar and holonomy pieces of the source frame rather than silently setting them to zero. State any Wess-Zumino and local-Lorentz gauge section.
2. Form `Q_epsilon P_40` on a gamma-traceless `H_hat` **second jet**, and form `3 epsilon-bar Gamma_[2 E_psi` from Eq. (25) on that same source jet. At theta zero the flat `Q` and `D` actions agree, but their ordered second-jet relations must obey the repository's frozen normal-form convention `{D_alpha,D_beta}H = i (C Gamma^a)_{alpha beta} p_a H` (`src/eleven_dimensional_superderivative_normal_form.rs`), not an assumed factor of two. The existing `H_0^0=H_1^0=1`, `p=e0` canary supplies a nonzero seed; a new second-jet lift is required, since its first-jet-only receipt cannot test supersymmetry.
3. Curl both sides of `c Q_epsilon P_40 = 3 epsilon-bar Gamma_[2 E_psi` modulo a two-form gauge shift, and solve the single unknown `c` from a nonzero exact coefficient. Check a second independent coefficient and at least one second momentum. A mismatch not removable by the same `c` is a signed witness against **this candidate assignment and gauge/convention branch**. A zero curl residual on those canaries only justifies extending to the full polynomial basis, not declaring a physical bridge. Mutation controls should flip the Eq. (40) coefficient and one three-form supersymmetry sign.
4. If proportionality survives, verify the entire allowed source-jet basis, source-gauge descent, metric and flux arrows, then the stronger local-potential relation or an explicit independent `E_A`. Only afterward compare all physical `F` columns and solve the target-side physical `K`.

The initial second-jet canary is small exact rational/`Q(i)` CPU work. A full basis comparison may justify GPU streaming, but not before the source convention and extraction are explicit. The current Eq. (40) first-jet canary (`receipt.json`) proves only the conditional exterior derivative and Bianchi identity. It reports `Psi_123=G_0123=1/48`; it does not constrain `c` or identify `G_4` physically. The existing raw `W` branch has a nonzero Bianchi residual, so no scalar rescaling can make that branch a physical closed four-form.

### Second-jet typing probe and stop condition

`scripts/fk/second_jet_typing_probe.py` and `second-jet-typing.json` check a genuinely independent antisymmetric second-jet direction against the frozen normal-form relation. At `p=e0`, the compatible symmetric base is `D_a D_b H=(i/2)(C Gamma^0)_{ab}H`; the added direction has `T_(0,16)=H`, `T_(16,0)=-H`, with the same gamma-traceless `H` as the first-jet canary. Its anticommutator and gamma-trace perturbation residuals vanish. The direction changes `D_0 Psi_123` by `+1/48`, while its opposite changes it by `-1/48`; the difference is `1/24`. Giving the reverse entry the wrong sign makes an exact anticommutator residual of `2`. The single `Psi_123` term contributes `-i/48` to one `D Delta` cell through the source's Eq. (1)/(24) Clifford injection. This last observation means the free direction is **not proved absent** from Eq. (25)'s gravitino input. Other p-form and even other p=3 terms may cancel after the complete Eq. (25) contraction; that has not been checked.

The proposed physical supersymmetry-curl canary cannot yet be typed without assuming the missing map: Eq. (25) gives a spinorial-frame vector-spinor containing `D Delta` and independent `D Psi`, whereas Becker's Eq. (1.2) uses a physical component gravitino in a different prepotential and reality convention. The precise missing object is a field/gauge/real-structure extraction identifying the Eq. (25) vector-spinor with that physical gravitino, together with its normalization relative to the component frame. Setting the independent scalar or the other solved holonomy derivatives to zero is a test branch, not a source theorem. Computing a scalar `c` from such a branch would be conditional and could not settle physical `A_3=c Psi_[3]|`. No large GPU job was launched.

## Theorem boundary

Failure of the `P_40` supersymmetry curl test would exclude `A_3=c Psi_[3]|` only in the stated source gauge and component convention. It would not exclude another `E_A`, derivative-mixed extraction, compensator, parent, or full off-shell 11D supergravity. Passing a complete physical bridge would establish a source-to-component curvature map, not irreducibility, not the unknown target `K`, and not off-shell closure.
