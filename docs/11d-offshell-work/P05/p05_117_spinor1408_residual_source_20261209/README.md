# Independent frozen two-residual source compiler

Source only. Compiles the frozen f0/f1 signed transports for eight new
full-mask points, disjoint from the 42 previously tested coordinates.
The ordered input contained 250,769 and 250,691 folded terms.
The 32 split center-rail lists have 164,570 nonzero entries. Each binary
list is ordered by (r,t,u,w), four u8 labels followed by its u16
little-endian residue. Sum the two rails for a residual. This compiler
does not consume physical data or evaluate a raw pole.

The source reuses Ward's exterior recurrence, with full exact j2/j4
antisymmetrizer comparisons and signed j6/j8 controls, and applies
the identical archived transverse derivative and center tables.
The mask-zero evacuation is independently assembled from the two
original vacuum-column coefficients in the pinned kernel, not
inferred by dividing the completed signed result. For each residual
and row it agrees with the sum of the two projected rails, including
the c multiplier on the raw center component and the chart's
migration sign. Separate [unit results](unit.json) replay the
right-annihilation recurrence at all eight sites and verify that
the full-mask weight differs from the empty-mask weight by
(-1)^popcount(t). The signed rows include this factor already.

[Receipt](receipt.json) binds the folded source, kernel, full-mask
sites, center calibration, tables and all binary lists. Runtime
list location: /private/tmp/p05-residual-independent.P37PWiij/rails.

Replay from the repository root with the original approved
source-only frozen packet and kernel paths TPL and KER:

    p=docs/11d-offshell-work/P05
    d="$p/p05_117_spinor1408_residual_source_20261209"
    w="$p/p05_117_spinor1408_vacuum_20261209"
    t="$p/p05_117_remaining_D7_source_20261209/held-out-test/reduction/ward-local/inputs/tables.json"
    c="$p/p05_117_spinor1408_scaling_20261209/center-receipt.json"
    q=$(mktemp -d)
    export CARGO_TARGET_DIR="$q/target"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin p05-1408-source-stencil-audit -- "$t" "$c" "$TPL" bf731cc53a182bf0822e07ec97a6b452431b7c62e14a3c9bcbea855b4e905613 "$w/residual-sites.tsv" 77f5afd67160481fa84909b01ed2ffc848d28b52ee2a09897224afc44c957ee5 "$d/prior-42.tsv" ed680df29c4c60adb0088ce1b19b1a659b10a8cb7774569a6b437173db5cec87 "$q/rails" "$KER"
    cmp "$q/rails/receipt.json" "$d/receipt.json"
    cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" --bin unit -- "$w/residual-sites.tsv" > "$q/unit.json"
    cmp "$q/unit.json" "$d/unit.json"
