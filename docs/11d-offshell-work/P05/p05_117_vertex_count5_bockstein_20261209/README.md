# Exact gravitational count-five calibration on the pinned trait

Source: archived standalone-117 tar SHA-256 a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f, member actual-wave-in-frame.json.gz (e4717440). The field chart here is the literal original 541b0ba5 bound by that member. The sparse outputs are headerless, numerically sorted (r, active-right mask, exterior mask, numerator, denominator) TSV. Exterior slot i has bit 1<<i and increasing exterior convention. There is no active-left matrix unit or unrecorded change of trait parameter.

At the archive point with radical coordinates 0,7 and active coordinates 24,31 equal to 1, the checker reconstructs the right Clifford creation, radical exterior multiplication, and normal contraction with the signed antidiagonal metric. Over the rationals it checks the full field differential and closedness of the equation, and checks that the constant field agrees with the normalized physical field and reads 1 in its original gauge chart.

Writing Q=Q0+delta D in the native count convention, the outputs satisfy Q0 f0=0 and e1=D f0+Q0 f1. Thus normal-field0 and first-equation are the same calibrated **class**, not identical raw cochains. This is an anchor for an equation-side functional, not a functional on a marked candidate by itself. See the [equation-side detector](../p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json). This calculation does not test either remaining summand.

Reproduction from this directory:
```sh
scratch=$(mktemp -d)
tar -xOzf ../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz actual-wave-in-frame.json.gz > "$scratch/wave.json.gz"
cargo run --locked --offline --release --manifest-path Cargo.toml -- "$scratch/wave.json.gz" field-chart.json "$scratch"
cmp "$scratch/calibration.json" calibration.json
```
