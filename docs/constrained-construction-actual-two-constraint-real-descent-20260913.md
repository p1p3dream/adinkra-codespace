# Pointwise Majorana descent of both actual constraint branches

This is a separate analytic extension of the bound real-image and actual-C
proofs. It does not change either receipt and does not claim a new numerical
real-form replay. The convention here is pointwise physical Majorana
conjugation, not the optional Fourier momentum-sign convention.

## 1. The momentum involution is the vector action of the same Spin element

Use the bound canonical real matrices C,G, the physical join K, and

    J=K^-1 conjugate(K)=i H B_Maj H,
    p^rho=M^-1 conjugate(Mp).

The earlier real-image proof establishes that J is in Spin(11,C), that
J^T C J=C, and that the actual Clifford bilinear satisfies

    J^T C G(p^rho) J=C G(conjugate(p)).

Let g_J be its vector action, so J G(v) J^-1=G(g_J v). Then

    C G(g_J^-1 p^rho)=C G(conjugate(p)).

The gamma map on vectors is injective and C is invertible. Consequently

    p^rho=g_J conjugate(p).

Thus this real structure is coefficientwise conjugation followed by one
and the same complex Spin transformation on momenta and Clifford labels.
Every canonical-real Lorentz-invariant polynomial symbol is fixed under
it. Functorial Weyl quantization preserves this conclusion.

## 2. The actual normalized 935 operator is canonical-real

The additional constraint uses the unique normalized intertwiner

    iota_935: Sym^4_0 V -> Lambda^8 S,
    B(D,p)=Weyl(iota_935(STF(p^4))).

All representations here use the canonical real gamma/Chevalley matrices.
The normalization is not inferred from a real spectrum alone: its value
on the real vector STF(z^4) is the actual SCALP4S1 seed. That seed contains
integer coefficients and is constructed from the real highest seed by
four real short-root lowerings and the real Casimir factors (C-20)(C-48).
The spectrum producer reads these coefficients as signed integers, and
its theta-to-PBW map uses only integer signs. There is no inserted phase.

Conjugating iota_935 coefficientwise gives another equivariant intertwiner
with the same value on STF(z^4). The bound multiplicity-one and nonzero
normalization therefore give conjugate(iota_935)=iota_935. This proves
reality of the unexpanded tensor, not just its reference-momentum value.
The real tracefree projector uses the real canonical vector metric.

Combining this fact with Section 1 gives

    rho B(D,p) rho^-1=B(D,p^rho).

The exact normalization and the constants -5280 and 960 are preserved.

## 3. Each branch, not merely their union, is preserved

The earlier proof already fixes q,A,s under this pointwise rho. The
operators M_+ and M_- are their bound real polynomial expressions. The
additional operator is

    N_old=q^2 product_(j in {1,2,4,5,6,7,8})(q^2-j^2 s)
          [B(D,p)-960 s^4].

Hence rho preserves M_+ and M_- separately, and also N_old. In particular

    rho(C_sigma(p))=C_sigma(p^rho),
    C_sigma=ker M_sigma intersect ker N_old.

Since F is likewise fixed, the actual image module M_C=F(C_sigma), its
intrinsic null fiber, and the constrained physical inclusion all carry
this real structure. No interchange of the two sign branches is needed.

For clarity, preservation of the physical image does not rely only on its
isomorphism with the physical image in the larger fiber. The scalar
Morita isotypic of M_C equals that of M: the entire ambient scalar
isotypic lies in C_sigma, and F commutes with Spin9. Its primitive scalar
line therefore has the same multiplicity one. Its active Clifford orbit
is the actual even physical submodule constructed by the actual-C proof.
This intrinsic characterization is preserved by rho. The construction
thus descends with the physical real (44+84 | 128) convention.

For the algebraic statement, form the global coherent image F(C_sigma)
over the polynomial momentum ring before restricting modulo s. Localization
and flat splitting recover the DVR image used above. Its null restriction
N_C is an equivariant coherent sheaf on the complex nonzero null cone X.
Generic freeness and transitivity of Spin(11,C) imply that N_C is locally
free on X. At the split generic point the unique even physical image is
stable under the full stabilizer Spin9 semidirect its null-rotation group,
not only under Spin9: the actual-C endpoint proof supplies all outgoing
radical and corrected null-rotation zero identities. The same intrinsic
Hom-image and equivariant Grassmann-section argument as in the bound
full-image descent proof therefore algebraizes and glues S_C to an
equivariant physical subbundle on X. Its map into the full-image bundle
is an isomorphism onto the earlier physical subbundle, by the generic
isomorphism and transitivity. No injectivity on the rest of N_C is implied.

The unique subbundle is preserved by the pointwise Majorana involution
just established and descends over the corresponding real nonzero null
orbit(s). This uses the algebraic sheaf and full stabilizer, not formal-DVR
character continuity alone. It supplies neither a global polynomial source
section nor explicit field
equations. It does not identify the old Q-generated graviton lattice with
C_sigma at null momentum, and it says nothing new about the origin or
off-shell irreducibility. A different Fourier convention must separately
track its action on M_+ and M_-; that variant is not claimed here.

## 4. Bound dependencies

- Real-image theorem receipt:
  `results/constrained_construction_physical_real_descent_v1/sealed_report.json`,
  SHA256 `c85d916be05ca16f592a4fa44193c092c1ff5d0b63f65038074c5e153ac6f975`.
- Actual-C bridge receipt:
  `results/constrained_construction_physical_socle_actual_c_v1/sealed_report.json`,
  SHA256 `5423aabebccc62df63dd92151f292c7b836b562c7ea0c2526c11ca94e13e3a98`.
  All nine direct bindings were independently rechecked.
- Original constraint receipt:
  `results/smaller_graviton_two_constraints_v1/sealed_report.json`,
  SHA256 `ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78`.
- Actual seed:
  `results/momentum_quartic_scalar_seed_v1/device.json.bin`,
  SHA256 `d43090ac2d0bbdebe513b932ed9ac53acbdb61694ac932244f959d0683aa212c`.
- Seed producer:
  `cuda/momentum_quartic_scalar_seed_v1.cu`,
  SHA256 `2df7821ef66a8de14b011a88a6231c897b89b2689229dcbde96aeda8ed4091f3`.
- Spectrum and integer PBW interface:
  `cuda/momentum_quartic_scalar_spectrum_v1.cu`,
  SHA256 `ebea89afe3bfe7ae0daa8aee2d0e5ca77ac225085267bac2ad2bf2275717c299`.

The last three hashes were checked against the original constraint seal.
Its proof binds the real reference-momentum normalization and uniqueness;
no uncomputed general tensor table is being presented as an export.
