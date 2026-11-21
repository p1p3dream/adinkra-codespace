# Conditional metric BF/FB phase constraints

Date: 2026-10-28. **Superseded as a physical candidate.** This extends `linearized-bf-ratio.md` under its unit-weight, same-signature assumptions. The longer primary source explicitly uses unweighted brackets and the opposite metric signature. Retained as a diagnostic for why those naive assumptions fail. The corrected complexified scalar equations are in `source-signature-adapter.md`.

In arXiv:0903.0259v1, Eq. (11) on p. 4 has the terms

```text
(i kbar/4) h*^{mu nu} bar(xi) gamma_mu psi_nu
-(kbar/8) psi*^mu gamma^{alpha beta} xi partial_[alpha h_{beta]mu}
```

Eq. (20) sets `kbar=1` on the interacting branch. Assume independent symmetric `h_ab` coordinates, unit-weight symmetrization and antisymmetrization, identical `C gamma_lower` and `gamma_upper` ordering to the stored arrays, and no unaccounted Grassmann, charge-index or imaginary-antifield phase. The last assumption is particularly unverified: the paper calls `psi*` purely imaginary. Under these assumptions the first term gives `i/8` times the off-diagonal symmetric bracket, or `i/4` on a diagonal entry. Antisymmetry of `gamma^{alpha beta}` collapses the second term to `-1/8 gamma^{alpha beta} xi partial_alpha h_{beta mu}`. The stored BF metric bracket is `+1` off diagonal and `+2` on diagonal; the stored `six_FB/6` metric coefficient is `-1/2 gamma^{p j}` for a nonzero `p != j` entry. Thus both off-diagonal and diagonal slots give the same matching equations.

Write `h_I=a h_P`, `psi_I=c psi_P`, `epsilon_I=d xi_P`, and `partial=s p` with `s` the chosen Fourier phase. Matching the two metric arrows requires

```text
a i/(8 c d) = 1
c s/(8 a d) = 1/2
therefore d^2 = i s/32, and c/a = i/(8d).
```

For `s=+i`, this says `d^2=-1/32`; for `s=-i`, it says `d^2=+1/32`. These are **conditional necessary relations**, not a choice of phase or a proof of physical reality. A different antifield projection, source bracket weight, index placement, or sign convention changes them. In particular the paper's spinor index and charge-matrix orientation have not been joined to the frozen Majorana payload term by term. The three-form BF equation gives the separate conditional ratio `b/a=i/(8 ktilde)=+/-1/sqrt(2)` from `linearized-bf-ratio.md`; the three-form portion of `six_FB` has not been compared. The free gauge laws, Euler terms, nonlinear branch and full anticommutator also remain outside this calculation.

Under the same unit-weight bracket assumption, the free source gauge laws can be aligned with the *formal* internal `K` by parameter definitions `xi_I=(a s/2) epsilon_P`, `Lambda_I=(b s/3) Lambda_P`, and `epsilon_gauge,I=c s epsilon_gauge,P`. These are bookkeeping identities, not evidence that a common real convention exists for the supersymmetry and gauge sectors. A physical adapter must test nonzero entries of both BF and `six_FB`, including the flux terms, and its inverse field/parameter map.
