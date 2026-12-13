# Exact old 120 charge-pair transport

This verifies only the charge-pair part of the old `couplings.py:86–124` source construction. It does not inspect the physical seed, test the separate compact left 84 lift, or evaluate a physical column.

Use the graph `e_i + c e_(i+16)` with `c²=-1` and good-prime specialization `c=41224 mod 65521`. The two-leg native input `literal-root-controls.tsv` is the signed rational archive of the 45 native rotation matrices (digest in the manifest). The Cartan convention follows archived `vacuum.py:13–31`: first four native compact rotations, fifth normalizer `1/(2rt)` with `rt=-c`. The root convention follows the old couplings exactly, in particular the fifth vector pair `X5=e0+e9/(2c)`, `Y5=e0/2-e9/(4c)`; do not silently replace c by rt in those legs. Scaling each leg by four and each native matrix by two clears the root denominators.

The joint (doubled) Cartan weight (2,2,2,0,0) has exactly one exterior charge-pair mask, 3, i.e. e0 wedge e1. All five raisers kill it as identities over Q(c). Thus the normalized highest vector is +1 at mask 3 both exactly and after reduction. There is no nontrivial highest-weight kernel rank inference from one prime.

The exact lift from the ten-vector exterior three-form sends `X1 wedge X2 wedge X3` to that charge pair. It generates all 120 domain columns, checks every vanishing domain relation during transport, and checks all 5,400 generator/column equivariance equations over Q(c). The 960 nonzero entries have denominators dividing eight. Under the recorded basis order (ascending numeric three-form masks, lexicographic two-index charge masks), the exact map reduces to a matrix of determinant 62312 mod 65521, hence has a unit minor and gives an isomorphism over Q(c) and in the declared good-prime frame.

Termwise comparison against the original archived `pair` object (120 keys, each mapping to [charge-pair mask,residue] lists) matches every one of the 960 entries and all implied zeros. `termwise-comparison.json` binds the full operator archive and the portable pair extract. The exact source references, not executed in this certificate, are:

- `/private/tmp/p05-117-degree3-shared.M1XONH/couplings.py` SHA-256 `7565ad7119800d431eff72a8142441174cc0a790b1fdab21616c65fc41f1e685`.
- `/private/tmp/p05-117-highest.dICxVc/descendant/fullJ/degree1/vacuum.py` SHA-256 `28770afa62f94b1f4fd245877f478241bbf5545baa8ec72ef295cbc46eeece2e`.
- `/private/tmp/p05-held-t-c35.riPWF9t5/operator-tables.json` SHA-256 `3ab323218b0989e4973b5ce57ef92d57630b332a57758afcfcc5fa91ddb991e1`.

## Replay

Copy this directory into fresh scratch, then:

    sha256sum -c SHA256SUMS
    cargo run --offline --locked --release --bin p05-u84-contracted > replay-certificate.json
    cmp replay-certificate.json full-pair-certificate.json
    cargo run --offline --locked --release --bin compare -- archived-pair.json pair-exact-and-modular.tsv unused.json

The extract replay reports `archive_source_sha:null` because it does not pretend to reauthenticate the full archived operator file. To replay that binding, pass the full operator file in place of archived-pair.json and use a fresh output filename. No new physical data are requested.
