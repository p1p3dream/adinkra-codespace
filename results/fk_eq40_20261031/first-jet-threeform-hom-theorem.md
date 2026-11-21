# Unique H-hat first-jet three-form channel and its conditional exclusion

Date: 2026-10-31. This is an exact complex Spin(11) representation statement, followed by bounded component-law exclusions. It is not a physical 11D irreducibility theorem.

## Theorem: multiplicity one

Let `V` be the 11-dimensional complex vector representation of `Spin(11)`, `S` its 32-dimensional spinor, and `Hhat=ker(gamma:V tensor S -> S)`. The gamma-trace map is onto because multiplication by any non-null vector gamma is invertible. Hence `dim Hhat=11*32-32=320`, and semisimplicity gives `V tensor S = Hhat direct_sum S`.

The Clifford-Fierz decomposition is

```text
S tensor S = Lambda^0 V + Lambda^1 V + Lambda^2 V
            + Lambda^3 V + Lambda^4 V + Lambda^5 V.
```

Its dimensions are `1+11+55+165+330+462=1024=32^2`. The pinned real Majorana gamma matrices independently certify the full Clifford basis: all 1,024 gamma words of degrees 0 through 5 have exact Frobenius Gram matrix `32 I_1024`. `scripts/fk/first_jet_threeform_hom.py` checks this without floating point, using 32 disjoint signed-permutation supports and 15,872 zero inner products within their sign-pattern groups. Its input SHA-256 is `9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044`.

The standard vector-times-form decomposition has one exterior product `V tensor Lambda^2 V -> Lambda^3 V` and one contraction `V tensor Lambda^4 V -> Lambda^3 V`. No other `p=0,...,5` has a `Lambda^3 V` constituent; the remaining Cartan-hook parts have different highest weights. Therefore `Lambda^3 V` has multiplicity two in `V tensor S tensor S`. The removed `S tensor S` gamma-trace summand contains one copy. Thus

```text
dim Hom_Spin(11)(S tensor Hhat, Lambda^3 V) = 2 - 1 = 1.
```

This is the complete space of **momentum-degree-zero, Lorentz-equivariant maps linear in exactly one spinor derivative of `Hhat`**. [Gates and Nishino, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037), Eq. (40), gives such a map `P40`. The independent gamma-traceless canary `receipt.json` evaluates `P40` to `Psi_123=1/48`, so it is nonzero and spans the one-dimensional Hom space. Its receipt SHA-256 is `58175ec9f190a8581780f248462128993037097de83813830c862f745f0f3876`.

## Consequence for the fixed Eq. (25) frame hypothesis

Every H-only three-form in this first-jet category is `A_candidate=c P40` for some scalar `c`. The exact conditional curl test `conditional-eq25-p40-curl.json` fixes `c=921/70-5i/16` on the `p=e0`, `epsilon=e0` pivot under its declared Majorana bilinear and gamma-placement convention. The same `c` fails at independent `p=e2`: three nonzero residual cells for `epsilon=e0` and one for `epsilon=e16`, including `(0,2,4,5)=-727/672+i/96`. Because the nonzero pivot fixes `c`, **no H-only one-D three-form extraction** can satisfy the component curl in that particular scalar-zero, p2-zero Eq. (25) frame category. The receipt checks all 330 four-form cells in each of four `(p,epsilon)` cases and has SHA-256 `8364eb5735ad8f55ae244b5ef296571304aca07a39057e041b019ba8391391f0`.

The unquotiented raw Eq. (25) frame fails even without that two-momentum calibration. With `Hhat=0`, one independent p2 derivative-Lorentz coordinate leaves `P40` and its supersymmetry derivative zero but gives four nonzero trial component-law curl cells, each `-i/32`; see `p2-descent-obstruction.md` and receipt SHA-256 `95ebfb72962630fa08c86b91958052e51e0fae4b9667932ffddfde7454b0a552`. The p2-to-raw-frame map has rank 352 of 352, so no nonzero frame-only linear postprocessor annihilates the whole p2 orbit. This excludes a raw-frame identification on the full independent source domain for every `c`.

## Boundary

The theorem is about a specified representation category, not source authority that Eq. (40) `Psi_[3]` is physical `A_3`. Gates and Nishino call it a spinorial-frame holonomy form. The component-law exclusions assume the declared Eq. (25) frame and bilinear convention. They do not exclude another physical gravitino extraction, a source-defined Lorentz gauge section, scalar or compensator mixing, momentum-dependent maps, an independent super-three-form, or nonlocal operators. They do not complete physical `F`, identify `K`, or establish off-shell irreducibility. The exact machine receipt is `first-jet-threeform-hom.json`, SHA-256 `29ef8f93d8b25a5c662537bb82aebd25bfa9573d67e8653c52359ab0a9306538`. No GPU work was needed.
