# Retained row 7: signed bank and first-request dry price

At the existing retained tuple (1,3,252,65215), direct and reverse accumulation both give 120 nonzero signed open-dual requests (16 compact, 104 noncompact-leg). No physical seed values enter the two archives. Input packet and root-table bindings, deterministic input order and residue conventions are in the receipts.

The first request has ten ordered Ward words. The single cumulative preflight stopped at two words. Reusing that prefix, one bounded subpass per remaining word finished the request in 10,051,021 metered source moves total. The largest complete word needed 1,290,769 moves. This demonstrates feasibility for this request, not an all-row cost forecast. No new pole measurement.

Extract each archive into a separate scratch directory. The first-request archive uses the source archive's open-j.tsv, ordered root controls, tables and sealed prefix ledger; verified digest bindings are in its receipt. The original immutable scratch paths are recorded there. No runner in these archives should be used as a terminal scalar evaluator.
The original first-request manifest also pins the machine-specific producer binary. That binary was verified in scratch and is not distributed in this source archive.
