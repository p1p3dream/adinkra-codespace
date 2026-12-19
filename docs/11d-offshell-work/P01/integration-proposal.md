# Reference-core integration proposal

Date: 2026-10-28. The current core is compiled only by `src/bin/offshell11_core_tests.rs`, whose `#[path]` inclusion avoids changes to the preexisting modified crate entry point.

For reviewed integration, expose `src/offshell11/mod.rs` through a single crate library entry point and retain the standalone binary as a wire-fixture emitter. Do not add a second copy of the module tree or edit `src/main.rs` opportunistically. Keep the binary's `--emit-map-fixture` mode deterministic; the 306-byte output is checked by the independent Python reader.

The first production consumer should be a **read-only fixture import** of a small, explicitly hashed slice of `QGAUGEP1`, using the formal ring and no-phase contract in P00. A promoted import must require `MapEnvelope` metadata, exact `six_FB/6` scaling as a visible adapter, and both Rust and independent stream verification. It must not infer paper-to-array normalization from internal closure. Large-map writes need shard manifests, deterministic merge and resource bounds before they are used for a full replay.

Do not integrate P02 into the legacy component producers, modify historical result files, or claim off-shell closure from this reference core. P00's external source bridge and P01's remaining production-scale interfaces are separate review gates.
