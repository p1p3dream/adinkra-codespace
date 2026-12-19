# Full-32 ordinary forward tensor at timelike momentum

At \(p=e_0\) actual gauge fills \(h_{0\mu}\), \(A_{0ij}\), and \(\psi_0\). The remaining field representatives have \(55+120\) even and \(320\) odd directions, with no gamma-trace constraint or Euler reduction. The archived forward tensor here is \(\mathrm{FB6}/6\), evaluated at the time-axis index, not at zero momentum. At \(p=t e_0\) multiply by \(t\). No additional Fourier \(i\) is used.

## Literal channel basis

Use archived \(J=\Gamma_0\), spatial \(\gamma_i=\Gamma_i\), and \(C=-J\). The archived matrices obey \(J^2=-1\) and \(J=\gamma_1\cdots\gamma_{10}\). A charge column \(q\) is acted on from the left; chirality \(c=\pm1\) means \(Jq=ciq\). Let \(s=\operatorname{tr}h/10\), \(h^0=h-sI\),
\(a=\sum_{j<k<l}A_{jkl}\gamma_j\gamma_k\gamma_l\), \(a_i=\sum_{j<k}A_{ijk}\gamma_j\gamma_k\), and \(E(u)_i=\gamma_i u\). The components of \(A\) are alternating, with no extra factorial. The contracted spinor \(\tau(\psi)=\sum_i\gamma_i\psi_i\) satisfies \(\tau E=10I\).

| Input | Output | Basis tensor, before its coefficient | Coefficient |
|---|---|---|---:|
| Metric trace | \(16_c\) | \(sE(Jq)\) | \(1/2\) |
| Traceless metric | \(144_{-c}\) | \(J\sum_j h^0_{ij}\gamma_j q\) | \(-1/2\) |
| Three-form | \(16_{-c}\) | \(E(Ja q)\) | \(1/60\) |
| Three-form | \(144_c\) | \(J a_i q+(3/10)E(Ja q)_i\) | \(1/2\) |

Before division by six the metric law is \(-3J\sum_jh_{ij}\gamma_jq\) and the three-form law is \(\gamma_i Ja q+3J a_i q\). The latter has gamma trace \(Ja q\), using \(\sum_i\gamma_i a_i=3a\). All four basis tensors are nonzero on each of the two complex charge eigenspaces by real conjugation. The character count gives multiplicity one for each triple of source, charge, and target types, so these eight tensors exhaust the ordinary forward channels.

The checker authenticates the archived Clifford and gauge-arrow binaries, checks compact rotations, and compares all 1,792,000 spatial entries exactly, plus 573,440 zero spatial outputs on pure gauge inputs. It checks each chiral and trace projection without the Euler binary. The earlier W65 checker reconstructed the unreduced words; this receipt splits them into the normalized target channels. For a single \(120\) twist the natural next check uses only the highest-weight multiplicity vectors at the listed degree pairs and polarized creation/contraction, not a carrier-sized matrix. The reverse table was verified separately.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_rest_forward.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_rest_forward-20261202.json

Receipt SHA-256: bd1c90d656f1f5b463f8536315224118b59015de86619130ed4a21ff90796541.
