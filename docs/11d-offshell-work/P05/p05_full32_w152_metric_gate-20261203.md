# The W152 paired metric channels pass at normalized timelike momentum

The selected \(120_+\oplus(16_+\oplus16_-)_{-}\) carrier can reproduce the ordinary trace and traceless metric forward arrows with real isometric sections and the same signed-adjoint reverse metric arrows at \(p=e_0\). This is a restricted timelike gate. It does not fit any three-form arrow, construct a stationary action outside these sections, or address the null spectrum.

In old type order \((1,54,120,16_-,144_-,16_+,144_+)\), the positive and negative multiplicities are respectively \((2,4,7,2,5,2,5)\) and \((2,0,4,4,3,4,3)\); the negative spinor twists have reversed physical parity. In particular the ordinary traceless metric is entirely positive, but both signs support the gamma-traceless gravitino. This is why the definite-block veto for \(54_+\oplus1_-\) does not apply.

## Metric trace

Choose any compact-equivariant real scalar entrance in the negative spinor pair with the actual norm. For \(h=I\) the old signed square is \(-45/2\). The literal trace arrow \(q\mapsto E(Jq)/2\) has exactly the same charge inner products by the archived trace weights. On the carrier, the charge image of the scalar lies wholly in the negative trace-spinor isotypes by compact covariance, and has those inner products by the real Clifford identity. It therefore defines a common real isometric trace-spinor section. The signed adjoint reproduces the scalar return. No \(144\) can occur in this scalar channel.

## Traceless metric

Use the real degree \(2/14\) pair in the selected positive \(120\) twist. The degree-two source is the unique \(54\) in \(\operatorname{End}(\Lambda^2 S_+)\), with the dual wedge identified with the real \(120\) twist. Its chiral charge product has one gamma-traceless highest line. Reconstructing that line with the compact raising equations gives a source squared norm of 336 and wedge-image squared norm of 504. The image has 200 nonzero entries and gives a fixed line in the two-copy degree-three target; the chosen readout need not use the orthogonal line. Thus the squared unit reduced creation coefficient is \(504/336=3/2\). The normalized real degree pair contributes \(1/\sqrt2\) at degree two, cancelled by the unit polarized charge coefficient \(\sqrt2\). The other real chiral contribution is obtained by conjugation and uses degree 13.

The ordinary reduced target has square 6 in these units, from the literal square 2 on the old product with squared channel projection \(1/3\). Put the positive gravitino component on that fixed image line with squared norm \(6/(3/2)=4\). Its phase is chosen to match the actual old arrow, and conjugation fixes the other chirality. Add any negative gamma-traceless component of squared norm 3 in the available copies. It is invisible to the traceless metric arrow because the metric has no negative entrance. The signed pullback is exactly \(4-3=1\), and the positive readout recovers the prescribed forward coefficient. The matching reverse coefficient follows from the normalized ambient and ordinary Ward adjoints, not from an independent fit. There is no metric-to-spinor-trace channel for this traceless input by the charge-product character.

The numbers 4 and 3 describe this construction, not a global optimum over metric modes. Passing these two metric channels does not give a paired three-form arrow or override any null-trait obstruction.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_w152_metric_gate.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_w152_metric_gate-20261203.json

Receipt SHA-256: b9749b7817f5ca07e72ae0118250e444ba75ad12193c0021f24da7e43179946b.
