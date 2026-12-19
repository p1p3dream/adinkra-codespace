# The ordinary 11D kinetic has exactly 256 simple zeros on the unramified null trait

For the archived free Einstein, three-form and Rarita-Schwinger actions, after quotienting by the true gauge image on **both** opposite traits, the elementary factors are
\[
 \text{Einstein: }1^{11},\ \delta^{44};\qquad
 \text{three-form: }1^{36},\ \delta^{84};\qquad
 \text{Rarita-Schwinger: }1^{192},\ \delta^{128}.
\]
Here exponents on the grouped expressions denote multiplicity: every nonunit factor has order **one**, not order 44, 84 or 128. In particular the determinant order is **256 in \(\delta\)**, with 239 unit factors and total quotient size 495. This is the determinant target for the lattice test, established independently of on-shell degree counts.

## Actual gauge chart

Use the unramified covector chart
\[
 k=(e_0-e_1)/2,\quad \ell=(e_0+e_1)/2,\quad
 p=k+\delta\ell,\quad p_0=(1+\delta)/2,\quad p^2=-\delta.
\]
In the archived polynomial convention the field gauge maps are
\[
 g_h(\xi)_{ij}=p_i\xi_j+p_j\xi_i,\qquad
 g_A(\Lambda)=p\wedge\Lambda,\qquad g_\psi(\epsilon)_i=p_i\epsilon.
\]
Set all time-index field coordinates to zero. For \(h\), the removed coordinates \(h_{0\mu}\) give a gauge pivot determinant \(2p_0^{11}\): \(h_{00}\) pivots first on \(2p_0\), then each \(h_{0i}\) on \(p_0\). For \(A\), the effective gauge parameters can be chosen with \(\Lambda_{0i}=0\), because \(p_0\) is a unit and the change \(\Lambda\mapsto\Lambda+p\wedge\lambda\) leaves \(p\wedge\Lambda\) unchanged; \(\lambda_0=0\) already suffices to eliminate all \(\Lambda_{0i}\). The 45 parameters \(\Lambda_{ij}\) then pivot onto \(A_{0ij}\) with determinant \(p_0^{45}\), accounting for the full reducible two-form gauge image. For \(\psi\), the \(\psi_0\) pivot has determinant \(p_0^{32}\). These determinants are units over the actual normal ring, not only at generic momentum. At the opposite momentum the sign changes but the same chart is unobstructed.

The checker also verifies the full polynomial \(K G=0\) in each sector on the trait, including all 55 original two-form gauge parameter columns. It verifies the left opposite identity as well. Thus deleting the time coordinates evaluates the actual paired form on two free quotient charts of ranks \(55,120,320\); it is not an arbitrary restriction discarding field equations.

## Exact unit and normal-crossing minors

The checker authenticates the archived \(\mathrm{EQSUSYP1}\) binary and evaluates its quadratic and linear coefficients directly on this trait. With constant nonzero rational rescalings to use integers, it constructs a principal unit block \(C\) of the exact reduced constant matrix \(K_0\), and a normal crossing \(N K_1 N^T\), where the rows of \(N\) give an exact kernel basis. These are the checked determinants:

| Sector | Rank of \(K_0\) | \(\det C\) | Normal-kernel dimension | \(\det(N K_1 N^T)\) |
|---|---:|---:|---:|---:|
| Einstein | 11 | \(2^9\) | 44 | \(3^2 2^{124}\) |
| Three-form | 36 | \(1\) | 84 | \(2^{168}\) |
| Rarita-Schwinger | 192 | \(3^{32}2^{128}\) | 128 | \(3^{32}2^{128}\) |

The basis made of the unit-coordinate columns and the kernel vectors has determinant 1 in all three calculations. The receipt lists the principal pivot columns. The even kinetic is unchanged at the opposite momentum and the odd kinetic changes sign; these signs do not affect the elementary orders or the units.

In this constant basis the first block is \(C+O(\delta)\), the mixed blocks start at order \(\delta\), and the kernel block starts at \(\delta N K_1 N^T\). Eliminating the unit block therefore changes the kernel block only at order \(\delta^2\). The remaining block is \(\delta\) times a matrix with invertible constant part. This proves each simple elementary factor over the unramified normal ring, without truncation or a possible higher-order ambiguity. The leading determinants in the archived physical normalization on this chart are respectively \(-9/2^{87}\), \(1/2^{192}\), and \(3^{64}/2^{64}\).

The familiar light-cone splitting also explains the counts. The transverse traceless metric and transverse three-form carry the \(p^2=-\delta\) factor, while the longitudinal metric equations and the three-form components with one longitudinal spatial index use \(p_0^2\) units. On the transverse gamma-traceless gravitino the slash factor \(C(p_0\Gamma_0+p_1\Gamma_1)=p_0I-p_1 T\), \(T=\Gamma_0\Gamma_1\), has unit and \(\delta\) blocks; the remaining longitudinal/trace pair is removed by a unit off-diagonal \(p_0\) block. The certificate uses the literal kinetic matrices rather than taking those counts as assumptions.

No strict off-shell supersymmetry of the ordinary fields is inferred. This verifies their kinetic equations, actual gauge quotient, and normal elementary factors only.

Replay with NumPy and SymPy; a FLINT ground type accelerates the exact integer determinants:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_ordinary_unramified_smith.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_ordinary_unramified_smith-20261203.json

Receipt SHA-256: 6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0.
