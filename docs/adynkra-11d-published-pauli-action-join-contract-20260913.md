# Published Pauli action tensor join

Source: arXiv:1907.02080v3, Appendix C.1, with the already specified
bilinear convention and overall action factor -1/2.
https://arxiv.org/pdf/1907.02080v3

For each increasing four-form F=(a,b,c,d), compare the complete matrix

  2 Mhat(F)_(mu s,nu t)
   = [C Gamma^mu Gamma^(abcd) Gamma^nu
      -C Gamma^nu Gamma^(abcd) Gamma^mu]_(s,t).

These are ordinary gamma products around the antisymmetric four-form,
not a fully antisymmetric gamma6. Repeated vector indices must retain
metric contraction terms. Load Mhat from the previous off-shell F2
payload in its documented right-major, left-minor convention.

Check all 330*352*352=40,888,320 entries, including zeros and repeated
vector components. All construction and comparison arithmetic is exact
on the GPU; require all four validation modes and nonzero controls.

The normalized antisymmetrized gamma product is the source Pauli tensor
for a unit increasing four-form after the 4! contraction is accounted for.
Combined with the bilinear/action sign map, its ordinary-flux coefficient
is our 1/8 Mhat. Averaging F and Fhat then supplies X/2 at quartic order.
This explicit tensor test is separate from merely identifying its Lorentz
shape or fitting the on-shell Pauli coupling. It is not a new local
Noether proof or an irreducibility result.
