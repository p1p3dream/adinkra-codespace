# Rows 72 through 75: bounded panel on the natural 72-row carry

The [row-70 unit certificate](p05_full32_metric_d9_genuine_row70_unit-20261203.md) gives one exact common lift on natural rows 0 through 71. Its independently materialized unit is 61020 modulo 65521. This panel reads only the continuation on rows 72 through 75, using that carry and the unchanged caps.

The weighted old lift and all 30 corrected kernel columns are materialized on the four new rows. After the old lift, the residual is **(61550, 64740, 22866, 61154)** modulo 65521. The four corresponding target-augmented minors of the fixed 72-column square are 51759, 42668, 13625, and 65088. Each is a unit, so the selected 72-column span alone fails each additional row. All 47 completed candidate columns vanish in the four-row quotient at this prime. That modular observation is not a characteristic-zero upper bound on the enlarged span or an exclusion of the full genuine image.

The 22100 left-0/raw-right-3 kernel column committed its missing rows 68 through 71 but hit the right-move cap on rows 72 through 75 (next demand 2034232; remaining allowance 2034231). The generic candidate queue also retried the previously capped 22111 left-0/raw-right-4 prefix and hit the same exterior cap (next demand 6713431; remaining 6713427); its left-1 companion was stopped before a read. Count neither 22111 entry as a new test. No capped read was used as a zero. The one panel took 250.39 s, with peak RSS 1,745,108,992 bytes and 412 committed literal cells. No source/top replay, new cap, second panel, or rows beyond 75.

[Independent panel audit](p05_full32_metric_d9_genuine_panel72_joint-20261203.json) · [Literal ledger](p05_full32_metric_d9_genuine_panel72_joint-20261203-ledger.json).
