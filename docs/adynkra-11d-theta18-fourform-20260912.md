# Two-derivative theta-18 four-form comparison

September 12, 2026.

## Result and scope

The full determining-sector verifier passes 6,886,656 modular checks,
zero residuals, full memcheck and synccheck, and two identical ordinary
replays. The ordinary pair took 1.380 seconds including file IO.
The independent frozen check passes 1,024 new sources without refitting.
The receipt is `results/scalar_theta18_fourform_v1/report.json`.
This is a constrained comparison, not full off-shell irreducibility.

## Explicit polynomial identity

TH19BAS1 supplies twenty-eight primitive degree-six fermion seeds Ai.
Define Gi=Alt14(Q_G Ai)/di, with top-coordinate divisors from TH18TOP1.
The used divisors are d0=12, d1=d2=48, d7=d8=16. The degree-six Gi
remain unaltered by the two extra derivative indices. The independent
target is T18=12*T19=(9/8) F_C, preserved with divisor one.

```
BE = 69708661005699828770860800 G0
BL = 259696466548310254237632000 G0
BEE = 1120555186586184453677491415 G0
    - 1885525435322159023756151965 G1
    - 15719622890771306169793362375 G2
    - 231641840755949908618083024 G7
    + 2553663262959750364050887424 G8
c = 69867102234256901439232498560000
R_fe = p_f (BE E_e + BL L_e) + BEE E_e E_f
R_fe | C = c p_f p_e T18
F2 = 8/(9c) SymTr0(R)
```

B0 and all unlisted coefficients vanish. Composition acts right to
left, with only constant rational denominators. The degree-eight map
uses the frozen vector
`results/scalar_theta18_two_derivative_probe_v1/family0_order1_report.json.fit.bin`.

## Globality and exactness

The source is Lambda^14 S with 218,400 r=2 basis elements and a
227,480-element r<=2 intermediate catalog. Degree eight gives output
boost weight r+1; the dressed four-form maximum is three, so r>=3
vanishes. The 84 transverse G_(0ijk) coordinates and their checked
exact gamma-mask support determine the r=2 output. The null-boost
support lemma supplies completeness on the constrained source and
covariance extends the fibre identity over the punctured null cone.
No unsaturated-origin statement or inverse momentum is used.

The six-prime product is GPU-checked above 2^177. Each coefficient is
below 2^118 and each integer residual below 2^174, using the same
28-seed bound stated in the theta-18 Weyl proof. Zero modular residues
therefore force exact integer zero. Modular products and sums fit
signed 64 bits. No coefficient reconstruction occurs in the final run.

Target mutation detects 970,368 coefficients. Removing the one-body
part of L detects 1,128,064 first-prime residues. Independent sorted
exterior controls check 132,496 E terms; 676 uncompressed direct L
controls agree and 648 detect its one-body mutation. The independent
frozen check detects 4,586 target mutations. The fitting ranks are
7,7,7 at each recorded rank-check prime.

Every final kernel is checked to have zero shared memory. Full-source
memcheck, synccheck, and exact replays supplement unique-output and
atomic-write ownership reasoning. Mathematics runs on the GPU; host
work is compilation, orchestration, IO, serialization, and hashing.
