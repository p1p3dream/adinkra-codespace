# Exact chirality marking for the degree-two 144 template

At p=k−2ℓ, n=k+2ℓ, let ε denote the TSV chirality, the eigenvalue sign of Γ(p)/(2c), c²=−1. Then the actual native center assigns the projectors as follows:

| TSV ε | Center eigenvalue | Native vacuum image of Hε |
|---|---|---|
| +1 | −c | (1+cZ)P0(w128⊗seed)/2 |
| −1 | +c | (1−cZ)P0(w128⊗seed)/2 |

The older geometric plus/minus names label D5 weights so that geometric plus has center eigenvalue +c. They are therefore opposite to TSV ε. The two-bivector factor has center eigenvalue +1: the center sends every screen vector to its negative. A Fock vacuum has no degree-one charge-label center factor.

## Exact comparison

[center-mark.rs](center-mark.rs) reconstructs the 45 native Clifford label matrices from the pinned SQPGATE1 device at δ=1 and compares all entries against the archived literal-root controls. Use the four archived compact Cartans J_(1,2), J_(3,4), J_(5,6), J_(7,8), and H5=J_(0,9)/(2rt) with rt=−c. The group element is the ordered product of 2c times each Cartan on the spinor. The four compact scalar factors have c⁴=1, and the last scalar normalization is −1 on J_(0,9). This computes the exact native pure label action Z=(0 I; −I 0). In particular it distinguishes Z from its negative without using a modular read.

On the geometric linear forms the infinitesimal matrices are negative transposes of the native label matrices. The five planes commute, so the corresponding finite element is Z_geo=−Z_native^t=Z_native. Comparison with the geometric Γ(p) on all 32 labels gives Z_geo=−Γ(p)/2. At the marked compact reference this is Zλ15=−λ31 and Zλ31=+λ15; in the same basis Γ(p)λ15=+2λ31 and Γ(p)λ31=−2λ15. The signed [run](center-mark.log) used only the Clifford device and the literal generator table, not a native seed or physical row.

Use Hε=P560,ε(v*) as printed in source.log, without any further geometric coordinate rescaling. Assign it to the displayed centered P0 expression with coefficient +1 on the incoming unit compact highest mask w128. This is a normalization choice for a Hom direction, not a forced equality of physical norms. Apply that same chosen scalar throughout the 128 and 432 rows of the candidate. In particular send the normalized 432 highest to 4(J_(e3,e9)+J_(e4,e9)) of that same anchor, with the forward marked stabilizer convention. No extra c, factor of two, or phase is introduced by the chirality identification.
