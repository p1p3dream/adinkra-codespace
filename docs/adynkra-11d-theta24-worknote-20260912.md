# Theta-24 checkpoint, September 12, 2026

## Authoritative boundary

Thirty-nine suites pass local retrieval audit. The theta-24 four-form
full-source identity passes its exploratory run, but suite 40 is still
under final validation. Do not call theta 24 closed: its Weyl block is
unfinished. Do not call the all-level derivative degree two proven.

## Four-form result

See `adynkra-11d-theta24-two-derivative-fourform-20260912.md` for the fixed
formula, normalization, and exact arithmetic bound.

- Full constrained source: 10,322,390 octets.
- Full identity: 7,026,304,200 support coefficients, zero residuals.
- Target mutation: 25,659,648 nonzero entries.
- Final-code ordinary preflight passed, including 3,404 independent
  direct-versus-compressed L coefficients and 298 one-body-removal
  mutation entries.
- The final memcheck is running, followed by synccheck and exact replays.
- Seed and E-cache exports have already passed full memcheck, synccheck,
  and byte-identical ordinary replays. Local copies have been retrieved.

Sealed input folders:

```
results/scalar_theta24_fourform_operator_export_v1
results/scalar_theta24_e_cache_v1
```

Final pipeline:

```
scripts/run_scalar_theta24_two_derivative_fourform.sh
results/scalar_theta24_two_derivative_fourform_v1
```

Worker chain PID 503030 on stonkbot, using the shared scalar certificate
queue lock. Do not launch a duplicate. LAN SSH is working at
brandon@192.168.68.71. Tailscale hostname SSH currently asks for renewed
login approval.

## Weyl experiments

`cuda/scalar_theta24_weyl_probe.cu` tests the five undressed Weyl operators
obtained from the five theta-25 primitive fermion operators.

The first run had a too-small Gram-entry gate, recording bad=12. Its
reported ranks must not be used as a valid obstruction. The gate has
been raised to 131072 with a static int64 Gram bound, and a corrected
rerun is queued as PID 504217. Its output is `recheck_report.json`, not
the initial `probe_report.json`.

`cuda/scalar_theta24_dressed_weyl_probe.cu` tests the ten one-derivative
operators obtained from p W_i and W_i E_e, projected to the Cartan 7150
channel with T squared - 24 T + 80 = 192 Pi_7150. It computes the source
actions directly from the theta-25 cache before applying the Weyl
projector. This avoids allocating five full theta-24 Weyl caches.

The first compile attempted to include two prefix libraries which both
embed the older unguarded operator definitions. That is a build-layout
error, not a mathematical failure. It was fixed by using a single
ambient library include and an explicit copy of the eight-spinor source
operation namespace. No sealed library was changed. The corrected
probe is queued as PID 504062.

## Retrieval and auditing

Use:

```
python3 scripts/audit_supersymmetry_certificates.py . --include-theta25
```

Only after suite 40 is complete and retrieved, use:

```
python3 scripts/audit_supersymmetry_certificates.py . --include-two-derivative-theta24
```

The latter requires all forty suites and the new proof note. It must fail
if the final receipt is absent. The auditor now explicitly requires the
zero-shared-memory gate and synccheck receipt for suites 39 and 40.

## Bounded optimization before larger sources

A separate bitmask/combinadic source-action benchmark is queued as PID
505049. It checks all 10,518,300 source masks against the stored tuple
indices, compares 5,767,168 E-action entries against the existing exact
implementation, and times ten equal-work replays of each version. The
existing certificate is not modified or restarted for this benchmark.

The new independent Weyl crosscheck reads only the source metadata prefix
instead of loading an unused multi-gigabyte operator payload. It also
sets blocking host synchronization before creating the CUDA context,
so the host can sleep rather than busy-spin during synchronization.
This is not a claim of zero CPU use. See the official
[CUDA 12.6 device scheduling documentation](https://docs.nvidia.com/cuda/archive/12.6.2/cuda-runtime-api/group__CUDART__DEVICE.html).

Before extending the raw source layout much further, require a storage
and integer-range review. The current small-degree choose helper uses
32-bit intermediate multiplication, which is not safe for all middle
exterior degrees even when the final binomial coefficient fits. The
proposed Pascal-table/combinadic path avoids that intermediate product.
This does not affect the present degree-eight source. Do not copy the
current raw multi-operator cache layout blindly into the middle levels.
