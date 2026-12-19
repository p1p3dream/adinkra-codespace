# Standalone 117 stop gate

Project-local, coordinating thread only. The hook never contacts the compute host, runs a probe, sends a message, or changes a job. Normal milestones belong in progress messages. A notice that a child is working is a reason to monitor, not a reason to end the investigation.

**Install:** from the repository root, run the following commands. Use the interactive `/hooks` panel to review and trust **both** project entries (Stop and UserPromptSubmit). Trust is not set by this installer. The ignored release binary must remain in this checkout. Other projects, sessions and subagent stops are out of scope.

```sh
cargo test --locked --offline --release --manifest-path scripts/irreducibility-stop/Cargo.toml --target-dir target/stop-gate
cargo build --locked --offline --release --manifest-path scripts/irreducibility-stop/Cargo.toml --target-dir target/stop-gate
```

**Operator override:** send the standalone prompt `pause irreducibility` (also `stop` or `pause`). Send `resume irreducibility` to re-arm. A normal UI interrupt is never intercepted. If either hook misbehaves, disable it in the hook panel. The hook is not a scheduler and cannot keep a closed client running.

**Stop review:** When there is an authorized step, take it; when a child or compute job is active, inspect it and monitor without restarting it. If neither applies, inspect the actual queues and recent receipts. Use the exact review pathname from the continuation message. Write JSON atomically in that directory, for this turn only. Remain active if an independent audit, handoff or supported alternative is outstanding.

Required fields: `session_id`, `turn_id`, `scope` = `standalone-117-irreducibility`, `worker_check`, `queue_check`, `reason`, `authorized_next_steps`, `outstanding_handoffs`, `disposition`, and `evidence`. Both lists must be explicitly empty for a stop. Describe what was inspected in each check. Evidence is an object with an absolute `path` and lowercase `sha256` of an actual local receipt (not a directory, 64 MiB limit). The review expires after five minutes. Missing, stale, cross-turn or mismatched evidence blocks stopping. Repeated stop events are not a bypass.

- **decision:** supply `outcome` (`irreducible` or `reducible`), `module_and_base` naming the actual object and base being decided, and a distinct hash-bound `independent_audit`. Neither a selected-column rank nor a pinned carrier is a decision of irreducibility.
  A branch exclusion, free-quotient result, special fibre, or auxiliary example is not a terminal decision. Require `decision_target` = `strict-11d-offshell-modulo-gauge`, `scope_limited` = false, and explicit `strict_charge_argument`, `gauge_argument`, `wave_argument`, `irreducibility_argument`, and `alternative_routes_review`. Do not mark an open target closed to satisfy the gate. Report intermediate results while advancing supported alternatives.
- **external_blocker:** supply `blocking_kind` (`missing_external_input`, `authorization_required`, or `unavailable_infrastructure`), the specific `recovery_condition`, and `alternatives_checked`. A partial batch, per-pass cap, and normal queue wait do not qualify. Do not manufacture a blocker.

The hook enforces a documented review and checks evidence bytes. It cannot verify a mathematical theorem or attest that a written queue observation is truthful.
